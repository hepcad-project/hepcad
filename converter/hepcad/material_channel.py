# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The explicit materials mode as one object: reads the inputs, assigns and resolves, writes report and materials.gdml.

The converter calls this module at three points and otherwise runs the BOM matcher, so without an option of the explicit
mode nothing here runs.
"""

import csv
import hashlib
import io
import json
import os
from typing import Dict, List

from . import material_assign, material_emit, material_gdml, material_library, material_tables, material_tgeo
from .material_assign import Sources
from .materials import Definition, DefinitionSet, ElementFraction, MaterialsError, NistDatabase, Problem
from .step_materials import is_generic

EXPLICIT_MODE_OPTIONS = ("materials_defs", "materials_library", "assign", "assign_from_gdml", "materials_default",
                         "medium", "gdml_lenient", "allow_guessed_materials", "materials_init")
REPORT_NAME = "materials_report.json"
GDML_NAME = "materials.gdml"


def selects_explicit_mode(args) -> bool:
    """Only an option of the explicit mode selects it; no input file is read to decide it."""
    return any(getattr(args, option, None) for option in EXPLICIT_MODE_OPTIONS)


def mode_line(args) -> str:
    """The one line that says which materials mode runs, and in the explicit mode which option selected it."""
    selected = [option for option in EXPLICIT_MODE_OPTIONS if getattr(args, option, None)]
    if selected:
        return f"Materials: explicit mode (selected by --{selected[0].replace('_', '-')})"
    return ("Materials: BOM matcher; give --materials-defs or --materials-default for the explicit mode "
            "(docs/MATERIALS.md)")


def check_bom_matcher_table(args):
    """In the BOM matcher a parts table gives no BOM row; it stops instead of giving every part Default."""
    path = args.materials_csv
    if path and os.path.isfile(path) and not material_tables.read_bom(path) and material_tables.is_parts_table(path):
        return (f"{os.path.basename(path)} is a part,material table, which needs the explicit mode: "
                "add --materials-defs or --materials-default")
    return None


def _stop(message):
    return MaterialsError([Problem("unreadable", "", 0, "", message)], f"ERROR: {message}")


def read_definitions(spec, defs: DefinitionSet):
    """One --materials-defs value: FILE:FUNCTION of a C++ source, GDML by content, else a table."""
    source = material_tgeo.split_spec(spec)
    if source is not None:
        material_tgeo.read_definitions(source[0], source[1], defs)
        return
    if not os.path.isfile(spec):
        raise _stop(f"--materials-defs {spec}: no such file")
    with open(spec, encoding="utf-8", errors="ignore") as handle:
        first = handle.read(4096).lstrip()
    if first.startswith("<"):
        material_gdml.read_definitions(spec, defs)
    else:
        material_tables.read_definitions(spec, defs)


def _read_media_sidecar(path, defs: DefinitionSet):
    """The parts and the complete media of a --media-json sidecar: assignments, and definitions of their media."""
    with open(path, encoding="utf-8") as handle:
        sidecar = json.load(handle)
    order = list(sidecar.get("mediumParamOrder") or material_assign.PARAM_NAMES)
    for name, record in sidecar.get("media", {}).items():
        material = record["material"]
        if not material["density"] > 0.:
            # A TGeo world or dummy medium; a part that really names one stops as a name without definition.
            defs.notes.append(f"{os.path.basename(path)}: medium {name} has density 0 and is not read")
            continue
        raw = material.get("elements") if material.get("isMixture") else \
            [{"Z": material["Z"], "A": material["A"], "W": 1.}]
        elements = []
        for element in raw:
            known = defs.nist.element_by_z(int(round(element["Z"])))
            elements.append(ElementFraction(known.symbol if known else f"Z{int(element['Z'])}", int(round(element["Z"])),
                                            element["A"], element["W"]))
        definition = Definition(name=name, file=path, line=0, density=material["density"], exact=elements)
        definition.medium = [float(record["params"][key]) for key in order]
        defs.add(definition)
    return dict(sidecar.get("parts", {}))


def _table_rows(path):
    """The rows of --materials-csv: a file with any BOM row is a BOM, else it must be a part,material table."""
    if not os.path.isfile(path):
        raise _stop(f"--materials-csv {path}: no such file")
    rows = material_tables.read_bom(path)
    if rows:
        print(f"Read {len(rows)} BOM rows from {path}")
        return rows
    if material_tables.is_parts_table(path):
        rows = material_tables.read_parts(path)
        print(f"Read {len(rows)} rows of a parts table from {path}")
        return rows
    raise _stop(f"--materials-csv {path}: neither a BOM (no row starts CAD,Mechanical/Part) "
                "nor a parts table (its first row needs the cells part and material)")


class Channel:
    def __init__(self, args, default_nist):
        self.args = args
        self.nist = NistDatabase.load(args.g4_nist_json or default_nist)
        self.defs = DefinitionSet(self.nist, lenient=bool(args.gdml_lenient))
        self.sources = Sources(default=args.materials_default)
        self.mass_unit = args.bom_mass_unit
        self.allow_guess = bool(args.allow_guessed_materials)
        self.header_hashes: Dict[str, str] = {}
        self.interior_rules = []
        self.assignments = None
        self.resolved = None
        self.report = None
        self.medium_options = {}
        for spec in args.materials_defs or []:
            read_definitions(spec, self.defs)
            source = material_tgeo.split_spec(spec)
            if source is not None:
                with open(source[0], "rb") as handle:
                    self.header_hashes[source[0]] = hashlib.sha256(handle.read()).hexdigest()
        if args.media_json:
            self.sources.media_parts = _read_media_sidecar(args.media_json, self.defs)
        self.library_aliases = {}
        if getattr(args, "materials_library", None):
            self.library_aliases = material_library.add(args.materials_library, self.defs)
        self.defs.require_valid()
        for text in args.assign or []:
            self.sources.rules.append(material_assign.parse_assign(text))
        for text in args.medium or []:
            name, params = material_assign.parse_medium(text)
            self.medium_options[name] = params
        for path in args.assign_from_gdml or []:
            for volume, record in material_gdml.read_structure(path).items():
                self.sources.gdml_volumes.setdefault(volume, record)
        if args.materials_csv:
            self.sources.rows += _table_rows(args.materials_csv)

    # --- interiors

    def interior_matcher(self, rules):
        """A function for add_interiors with the BOM matcher's matching on the part's own name; remembers the rules that matched."""
        self.interior_rules = [[pattern, material, False] for pattern, material in rules]
        self._interior_by_part = {}

        def match(lid, name):
            hit = None
            for rule in self.interior_rules:
                if rule[0].search(name):
                    rule[2] = True
                    hit = hit or rule
            if hit is None:
                return None
            self._interior_by_part[lid] = hit
            return hit[1]

        return match

    def record_interiors(self, added):
        """Generated part ids from add_interiors; a --close-interior that named no part stops, as an --assign does."""
        unmatched = [rule for rule in self.interior_rules if not rule[2]]
        if unmatched:
            lines = "\n".join(f"  --close-interior {r[0].pattern}={r[1]} matches no part" for r in unmatched)
            raise MaterialsError([], f"ERROR: {len(unmatched)} assignment problem{'' if len(unmatched) == 1 else 's'}:\n{lines}")
        self.generated = {}
        for key, material in added.items():
            source = key.split("#i")[0]
            self.generated[key] = source
            self.sources.interiors[key] = (material, self._interior_by_part[source][0].pattern)

    # --- assign and resolve

    def run(self, leaf_ids, names, placements, volumes, in_field=None, guess=None):
        parts = material_assign.build_parts(list(leaf_ids), names, placements, getattr(self, "generated", {}))
        self.assignments = material_assign.assign(parts, self.sources)
        self.resolved = material_assign.resolve_names(self.assignments, self.defs,
                                                      guess=guess if self.allow_guess else None,
                                                      map_only=self._map_only(),
                                                      family=self._family_hint)
        material_assign.apply_media(self.resolved, self.medium_options, in_field, self.defs)
        self.report = material_assign.build_report(self.assignments, self.resolved, self.defs, volumes, self.mass_unit,
                                                   step=self.sources.step)
        if self.header_hashes:
            self.report["header_sha256"] = dict(self.header_hashes)
        if self.args.materials_library:
            self.report["notes"].extend(material_library.notes(self.args.materials_library, self.defs,
                                                               {a.material for a in self.assignments}, self.library_aliases))
        if self.sources.gdml_volumes:
            seen = {name for part in parts for level in part.chain for name in level}
            missing = sorted(set(self.sources.gdml_volumes) - seen)
            if missing:
                self.report["notes"].append(f"--assign-from-gdml: volumes not in the STEP: {', '.join(missing)}")
        self._by_id = {a.part.id: a for a in self.assignments}
        return self.report

    def _family_hint(self, name):
        return material_library.family_hint(name, self.nist, getattr(self.args, "materials_library", None))

    def _map_only(self):
        """Names that only a GDML given to --assign-from-gdml, and not to --materials-defs, assigned."""
        read = {os.path.realpath(spec) for spec in self.args.materials_defs or []}
        out = {}
        for assignment in self.assignments:
            if assignment.assigned_by.startswith("gdml:"):
                volume = self.sources.gdml_volumes[assignment.matched_name]
                if os.path.realpath(volume.file) not in read:
                    out.setdefault(assignment.material, volume.file)
        return out

    def material_of(self, lid) -> str:
        return self.resolved[self._by_id[lid].material].name

    def source_of(self, lid) -> str:
        return self._by_id[lid].assigned_by

    # --- outputs

    def emit_tgeo(self, in_field):
        return material_emit.emit_tgeo(self.resolved, in_field=in_field)

    def write_outputs(self, out_folder):
        warnings = []
        names = material_emit.write_gdml(os.path.join(str(out_folder), GDML_NAME), self.resolved, warn=warnings.append)
        self.report["warnings"].extend(warnings)
        self.report["compact_names"] = {m["name"]: names[m["name"]] for m in self.report["materials"]}
        with open(os.path.join(str(out_folder), REPORT_NAME), "w", encoding="utf-8") as handle:
            json.dump(self.report, handle, indent=1)
            handle.write("\n")

    def scene_records(self):
        return material_emit.scene_records(self.resolved)

    def print_report(self):
        print(material_assign.format_report(self.report))

    def print_summary(self):
        summary = self.report["summary"]
        print(f"Materials: {summary['parts']} parts, {summary['from_default']} from default, {summary['guessed']} guessed; "
              f"every part in {REPORT_NAME}")

    # --- --materials-init

    def write_starter(self, folder, leaf_ids, names, placements):
        """starter parts.csv and materials.csv from every assignment source, with the gaps marked; nothing is converted."""
        os.makedirs(folder, exist_ok=True)
        parts = material_assign.build_parts(list(leaf_ids), names, placements, {})
        assignments, missing, problems = material_assign.assign(parts, self.sources, strict=False)
        by_id = {a.part.id: a for a in assignments}
        reasons = {part.name: why.upper() for part, why in missing}
        for problem in problems:
            if problem.kind == "ambiguous":
                reasons.setdefault(problem.name, "CONFLICT: " + problem.message.split(": ", 1)[-1])
        part_lines = ["# parts.csv: fill in the empty material cells", "part,material,source"]
        order: List[str] = []
        seen = set()
        for part in parts:
            if part.name in seen:
                continue
            seen.add(part.name)
            found = by_id.get(part.id)
            if found is None:
                why = reasons.get(part.name) or material_assign._no_row(self.sources.rows).upper()
                part_lines.append(_csv_row(part.name, "", why))
                continue
            part_lines.append(_csv_row(part.name, found.material, found.assigned_by.replace(":row ", " row ")))
            if found.material not in order:
                order.append(found.material)
        material_lines = ["# materials.csv: fill in density and composition; suggestions are never applied by themselves",
                          "name,density_g_cm3,composition,also_known_as,suggestion"]
        # every density stated for a name, not step_materials.densities(), so that a name with two gets no suggestion
        stated = {}
        for material in (self.sources.step or {}).values():
            if material.density_g_cm3 is not None and not is_generic(material.name):
                stated.setdefault(material.name, set()).add(material.density_g_cm3)
        library = {}
        if not getattr(self.args, "materials_library", None):
            for name in material_library.LIBRARIES:
                entries, aliases = material_library.load(name, self.nist)
                library.update({material_library.fold_name(entry): (entry, name) for entry in entries.definitions})
                library.update({material_library.fold_name(alias): (entry, name) for alias, entry, _ in aliases})
        for name in order:
            if self.defs.resolve(name) is None:
                suggestions = []
                if len(stated.get(name, ())) == 1:
                    suggestions.append(f"density {next(iter(stated[name])):g} from the STEP file?")
                if material_library.fold_name(name) in library:
                    entry, which = library[material_library.fold_name(name)]
                    suggestions.append(f"{entry} of --materials-library {which}?")
                closest = self.nist.closest(name)
                if closest:
                    suggestions.append(f"{closest}?")
                material_lines.append(_csv_row(name, "", "", "", "; ".join(suggestions)))
        with open(os.path.join(folder, "parts.csv"), "w", encoding="utf-8") as handle:
            handle.write("\n".join(part_lines) + "\n")
        with open(os.path.join(folder, "materials.csv"), "w", encoding="utf-8") as handle:
            handle.write("\n".join(material_lines) + "\n")
        return len(part_lines) - 2, len(material_lines) - 2


def _csv_row(*cells) -> str:
    buffer = io.StringIO()
    csv.writer(buffer, lineterminator="").writerow(cells)
    return buffer.getvalue()
