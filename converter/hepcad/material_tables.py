# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The csv inputs of the explicit mode: the definitions table, the parts table and the BOM as an assignment source."""

import csv
import math
import os
import re
from dataclasses import dataclass
from typing import List, Optional

from .materials import STATES, Component, Definition, MaterialsError, Problem

_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")
_DEFINITION_COLUMNS = ("name", "density_g_cm3", "composition", "also_known_as", "state", "suggestion")


def _lines(path):
    """(line number, cells) of each row; comment and blank lines keep the numbering."""
    # utf-8-sig: a table saved as Excel's "CSV UTF-8" starts with a byte-order mark.
    with open(path, newline="", encoding="utf-8-sig", errors="ignore") as handle:
        for number, line in enumerate(handle, start=1):
            if line.strip() and not line.lstrip().startswith("#"):
                yield number, next(csv.reader([line]))


def _problem(path, line, message):
    return Problem("unreadable", os.path.basename(path), line, "", message)


def _formula_atoms(tokens, nist):
    """(symbol, count) pairs if every token is an element formula such as H2 or H2O; else None."""
    atoms = []
    for token in tokens:
        position = 0
        for match in _FORMULA.finditer(token):
            if match.start() != position or nist.element(match.group(1)) is None:
                return None
            atoms.append((match.group(1), float(match.group(2) or 1)))
            position = match.end()
        if position != len(token) or position == 0:
            return None
    return atoms


def _components(text, line, nist):
    """The composition cell as components; a ValueError says why it cannot be read."""
    tokens = text.split()
    if any(":" in token for token in tokens):
        out = []
        for token in tokens:
            ref, separator, number = token.rpartition(":")
            if not separator or not ref:
                raise ValueError(f"'{token}' is not NAME:FRACTION")
            try:
                out.append(Component("fraction", ref, float(number), line))
            except ValueError:
                raise ValueError(f"'{token}' is not NAME:FRACTION") from None
        return out
    atoms = _formula_atoms(tokens, nist)
    if atoms is not None:
        return [Component("atoms", symbol, count, line) for symbol, count in atoms]
    if len(tokens) == 1 and re.fullmatch(r"[A-Za-z_][\w.+-]*", tokens[0]):
        return [Component("fraction", tokens[0], 1., line)]
    raise ValueError(f"'{text}' is none of NAME:FRACTION ..., an atom formula such as 'H2 O', or a material name")


def read_definitions(path, defs):
    """Add the rows of a name,density_g_cm3,composition,also_known_as[,state] table to a DefinitionSet."""
    rows = _lines(path)
    try:
        _, header = next(rows)
    except StopIteration:
        raise MaterialsError([_problem(path, 0, "is empty")]) from None
    columns = {cell.strip(): index for index, cell in enumerate(header)}
    unread = [column for column in columns if column and column not in _DEFINITION_COLUMNS]
    if unread:
        defs.notes.append(f"{os.path.basename(path)}: columns not read: {', '.join(unread)}")
    if "name" not in columns or "density_g_cm3" not in columns or "composition" not in columns:
        raise MaterialsError([_problem(path, 1, "is not a definitions table: its header needs the columns "
                                                "name,density_g_cm3,composition")])

    def cell(row, column):
        index = columns.get(column)
        return row[index].strip() if index is not None and index < len(row) else ""

    for number, row in rows:
        name = cell(row, "name")
        if not name:
            continue
        density_text = cell(row, "density_g_cm3")
        composition = cell(row, "composition")
        density: Optional[float] = None
        if density_text:
            try:
                density = float(density_text)
            except ValueError:
                defs.problem("bad_value", path, number, name, f"density '{density_text}' is not a number")
                continue
        for alias in (a.strip() for a in cell(row, "also_known_as").split(";")):
            if alias:
                defs.add_alias(alias, name, path, number)
        if not composition:
            defs.problem("no_composition", path, number, name, "has no composition")
            continue
        tokens = composition.split()
        if density is None and len(tokens) == 1 and ":" not in composition and _formula_atoms(tokens, defs.nist) is None:
            if cell(row, "state"):
                # An alias takes everything from its target, so a state of its own would make the two disagree.
                defs.problem("bad_value", path, number, name,
                             f"is another name for {tokens[0]} and cannot have a state of its own; "
                             f"give it a density to define a new material with that state")
                continue
            defs.add_bare(name, tokens[0], path, number)
            continue
        definition = Definition(name=name, file=path, line=number, density=density)
        try:
            definition.components = _components(composition, number, defs.nist)
        except ValueError as error:
            defs.problem("bad_value", path, number, name, str(error))
            continue
        state = cell(row, "state").lower()
        if state:
            if state not in STATES:
                defs.problem("bad_value", path, number, name, f"state '{state}' is not one of {', '.join(STATES)}")
            else:
                definition.state = state
        defs.add(definition)


@dataclass
class TableRow:
    """One row that says which material a part has."""
    line: int
    part_number: str
    name: str
    material: str
    mass: float  # as in the file; nan if none
    source: str  # bom or parts


def is_parts_table(path) -> bool:
    """Whether a --materials-csv without BOM rows is a parts table: its first row has the cells part and material."""
    try:
        _, header = next(_lines(path))
    except StopIteration:
        return False
    cells = [cell.strip().lower() for cell in header]
    return "part" in cells and "material" in cells


def read_parts(path) -> List[TableRow]:
    """The rows of a parts table given to --materials-csv. A row names a part or a parent exactly: no part number, so no substring."""
    rows = _lines(path)
    try:
        number, header = next(rows)
    except StopIteration:
        raise MaterialsError([_problem(path, 0, "is empty")]) from None
    cells = [cell.strip().lower() for cell in header]
    if "part" not in cells or "material" not in cells:
        raise MaterialsError([_problem(path, number, "is not a parts table: its header needs the columns part and material")])
    part, material = cells.index("part"), cells.index("material")
    out = []
    for number, row in rows:
        name = row[part].strip() if part < len(row) else ""
        if name:
            value = row[material].strip() if material < len(row) else ""
            out.append(TableRow(number, "", name, value, math.nan, "parts"))
    return out


def read_bom(path) -> List[TableRow]:
    """The rows of a BOM with their line numbers: exactly the rows read_bom_csv keeps, whatever the header says."""
    out = []
    with open(path, newline="", encoding="utf-8", errors="ignore") as handle:
        reader = csv.reader(handle)
        for row in reader:
            if len(row) < 7 or row[0].strip() != "CAD" or row[1].strip() != "Mechanical/Part":
                continue
            part_number, name = row[2].strip(), row[4].strip()
            if not (part_number or name):
                continue
            try:
                mass = float(row[5])
            except ValueError:
                mass = math.nan
            out.append(TableRow(reader.line_num, part_number, name, row[6].strip(), mass, "bom"))
    return out
