# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The opt-in libraries of standard materials: --materials-library NAME, below every definition of the user."""

import csv
import functools
import os
from typing import Dict, List, Optional, Tuple

from . import material_gdml
from .materials import DefinitionSet, MaterialsError, Problem, fold_name

FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "materials_library")
LIBRARIES = ("standard",)  # the names --materials-library accepts


def paths(name, folder=FOLDER) -> Tuple[str, str]:
    """The GDML and the alias table of a library."""
    return os.path.join(folder, f"{name}.gdml"), os.path.join(folder, f"{name}_aliases.csv")


def families_path(name, folder=FOLDER) -> str:
    """The table of family names of a library."""
    return os.path.join(folder, f"{name}_families.csv")


def _never_mapped(alias) -> bool:
    return fold_name(alias) == "generic" or fold_name(alias).startswith("g4")


def read_aliases(path) -> List[Tuple[str, str, int]]:
    """(alias, entry, line) of an alias table; lines starting with # are comments."""
    out = []
    with open(path, newline="", encoding="utf-8") as handle:
        for number, row in enumerate(csv.reader(handle), start=1):
            if not row or row[0].startswith("#") or row == ["alias", "entry"]:
                continue
            if len(row) != 2 or not row[0] or not row[1]:
                raise MaterialsError([Problem("unreadable", os.path.basename(path), number, "", "needs alias,entry")])
            out.append((row[0], row[1], number))
    return out


def load(name, nist, folder=FOLDER) -> Tuple[DefinitionSet, List[Tuple[str, str, int]]]:
    """A library as a valid DefinitionSet of its own, and its aliases; a broken library stops."""
    gdml, aliases_path = paths(name, folder)
    library = DefinitionSet(nist)
    material_gdml.read_definitions(gdml, library)
    library.require_valid()
    aliases = read_aliases(aliases_path)
    problems = [Problem("unreadable", os.path.basename(gdml), definition.line, entry, "an entry is never a G4_* name")
                for entry, definition in library.definitions.items() if entry.startswith("G4_")]
    seen, entries = {}, {}
    for entry, definition in library.definitions.items():
        if fold_name(entry) in entries:
            problems.append(Problem("unreadable", os.path.basename(gdml), definition.line, entry,
                                    f"is the entry {entries[fold_name(entry)]} up to case and separators"))
        entries.setdefault(fold_name(entry), entry)
    for alias, entry, line in aliases:
        if fold_name(alias) in seen:
            problems.append(Problem("unreadable", os.path.basename(aliases_path), line, alias,
                                    f"is listed twice, as {seen[fold_name(alias)]} up to case and separators"))
        seen.setdefault(fold_name(alias), alias)
        if fold_name(alias) in entries:
            problems.append(Problem("unreadable", os.path.basename(aliases_path), line, alias,
                                    f"is the entry {entries[fold_name(alias)]} up to case and separators"))
        if entry not in library.definitions:
            problems.append(Problem("unreadable", os.path.basename(aliases_path), line, alias, f"names no entry {entry}"))
        if _never_mapped(alias) or alias in library.definitions:
            problems.append(Problem("unreadable", os.path.basename(aliases_path), line, alias,
                                    "is Generic, a G4_* name or an entry's own name, which an alias never is"))
    if problems:
        raise MaterialsError(problems)
    return library, aliases


@functools.lru_cache(maxsize=None)
def read_families(path) -> Dict[str, Tuple[str, Tuple[str, ...], int]]:
    """A table of family names, fold_name of the name -> (name, candidates, line); a malformed table stops."""
    out, problems = {}, []
    with open(path, newline="", encoding="utf-8") as handle:
        for line, row in enumerate(csv.reader(handle), start=1):
            if not row or row[0].startswith("#") or row == ["name", "candidates"]:
                continue
            if len(row) != 2 or not row[0] or not row[1].split():
                problems.append(Problem("unreadable", os.path.basename(path), line, "", "needs name,candidates"))
                continue
            key = fold_name(row[0])
            if key in out:
                problems.append(Problem("unreadable", os.path.basename(path), line, row[0], "is listed twice"))
            out[key] = (row[0], tuple(row[1].split()), line)
    if problems:
        raise MaterialsError(problems)
    return out


def load_families(name, nist, folder=FOLDER) -> Dict[str, Tuple[str, Tuple[str, ...], int]]:
    """The family names of a library, checked against its entries, aliases and the NIST names; a broken table stops."""
    library, aliases = load(name, nist, folder)
    path = families_path(name, folder)
    families = read_families(path)
    taken = {fold_name(text) for text in list(library.definitions) + [alias for alias, _, _ in aliases]}
    problems = []
    for key, (family, candidates, line) in families.items():
        if key == "generic" or key.startswith("g4") or key in taken:
            problems.append(Problem("unreadable", os.path.basename(path), line, family,
                                    "is Generic, a G4_* name, an entry or an alias, which a family name never is"))
        for candidate in candidates:
            known = nist.has(candidate) if candidate.startswith("G4_") else candidate in library.definitions
            if not known:
                problems.append(Problem("unreadable", os.path.basename(path), line, family, f"names no entry {candidate}"))
    if problems:
        raise MaterialsError(problems)
    return families


def family_hint(material, nist, selected=None) -> Optional[str]:
    """For a name that names a material family of a library, the error text listing its candidates, else None.

    Reads only the family table, so that a NIST database of the user's own never makes the library itself an error;
    the G4_* names it lacks are left out. selected: the library that --materials-library selected.
    """
    for name in LIBRARIES:
        found = read_families(families_path(name)).get(fold_name(material))
        if found is None:
            continue
        entries = [c for c in found[1] if not c.startswith("G4_")]
        listed = [", ".join(entries) + ("" if name == selected else f" (with --materials-library {name})")] if entries else []
        listed += [c for c in found[1] if c.startswith("G4_") and nist.has(c)]
        if not listed:
            return (f"names a material family, not one material; its candidates {', '.join(found[1])} are not in the "
                    f"NIST database. Name a material with --assign, a row of a parts table, or <material cad=...> in "
                    f"the compact file")
        return (f"names a material family, not one material; candidates: {', '.join(listed)}. Pick one with --assign, "
                f"a row of a parts table, or <material cad=...> in the compact file")
    return None


def add(name, defs: DefinitionSet) -> Dict[str, str]:
    """Adds the entries and aliases of a library below what defs already holds; returns the aliases used, alias -> entry.

    A name the user defines, or gives as another name, keeps the user's meaning, and a note says which entry it hides.
    A name spelled exactly as one of the user's or the library's means that. Other spellings match with case and
    separators folded (fold_name), the user's names first, then the entries, then the aliases; a library name that is
    the user's up to folding gets a note.
    """
    library, aliases = load(name, defs.nist)
    _, aliases_path = paths(name)
    taken = set(defs.definitions) | set(defs.aliases) | set(defs.bare)
    users: Dict[str, List[str]] = {}
    for own in sorted(taken):
        users.setdefault(fold_name(own), []).append(own)
    # two names of the user's that fold together match only as written
    defs.folded.update({key: owns[0] if len(owns) == 1 else None for key, owns in users.items()})
    for entry, definition in library.definitions.items():
        if entry in taken:
            defs.notes.append(f"{entry}: your definition overrides the entry of the {name} library")
            continue
        definition.library = name
        defs.definitions[entry] = definition
        defs.folded.setdefault(fold_name(entry), entry)
    added = {}
    for alias, entry, line in aliases:
        if alias in taken:
            if _meaning(defs, alias) != entry:
                defs.notes.append(f"{alias}: your meaning is kept; the {name} library would map it to {entry}")
            continue
        defs.folded.setdefault(fold_name(alias), alias)
        defs.aliases[alias] = (entry, aliases_path, line)
        added[alias] = entry
    for spelling in [e for e in library.definitions if e not in taken] + list(added):
        owns = users.get(fold_name(spelling), [])
        if any(_meaning(defs, own) != _meaning(defs, spelling) for own in owns):
            defs.notes.append(f"{spelling}: the {name} library's {_meaning(defs, spelling)} by this exact spelling; "
                              f"{' and '.join(owns)} {'keep' if len(owns) > 1 else 'keeps'} your meaning in the others")
    return added


def _meaning(defs: DefinitionSet, name) -> Optional[str]:
    """The name of the definition a name resolves to, None if it resolves to nothing."""
    found = defs.resolve(name)
    return found.name if found is not None else None


def notes(name, defs: DefinitionSet, used_names, aliases: Dict[str, str]) -> List[str]:
    """What the report says about the library: each alias a part used, and each entry a used composition reaches.

    used_names: the material names of the parts. An alias whose entry the user overrides says so; a part that names an
    entry by a folded spelling is noted too.
    """
    out = []
    for used in sorted(set(used_names), key=str.lower):
        spelling = used if used in aliases else defs.library_spelling(used)
        if spelling in defs.definitions and defs.definitions[spelling].library:
            out.append(f"{used} is {spelling} of the {name} library")
        if spelling not in aliases:
            continue
        entry, final = aliases[spelling], defs.resolve(spelling).name
        if final == entry and defs.definitions[entry].library:
            out.append(f"{used} is {entry} of the {name} library")
        elif final == entry:
            out.append(f"{used} is {entry} of the {name} library; your definition of {entry} is used")
        else:
            out.append(f"{used} is {final}: the {name} library spells {entry} so, and your definitions give {entry} as {final}")
    seen, reached = set(), {}

    def walk(definition):
        if definition.name in seen:
            return
        seen.add(definition.name)
        for component in definition.components:
            if isinstance(component.ref, str):
                what, value, _ = defs._reference(definition, component.ref)
                if what == "material":
                    target = defs.definitions[value]
                    if target.library:
                        reached.setdefault((definition.name, component.ref), value)
                    else:
                        walk(target)

    for used in used_names:
        canonical = defs._canonical(used) or defs._canonical(defs.library_spelling(used) or "")
        if canonical and not defs.definitions[canonical].library:
            walk(defs.definitions[canonical])
    out.extend(f"{owner}: its component {ref} is {entry} of the {name} library"
               for (owner, ref), entry in sorted(reached.items()))
    return out

