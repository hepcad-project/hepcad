# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""GDML as a source of material definitions and of volume-to-material assignments.

Accepts a full <gdml> document, a bare <materials> and the <xml><materials> wrapper. Only <define>, <materials> and the
volumes of <structure> are read. Parsed with expat directly because every problem has to name its line.
"""

import os
import re
import xml.parsers.expat
from dataclasses import dataclass, field
from typing import Dict, List

from .materials import Component, Definition, Element, ElementFraction, MaterialsError, Problem, quantity

ROOTS = ("gdml", "materials", "xml", "lccdd")
_POINTER = re.compile(r"0x[0-9a-fA-F]+$")


def _strip(name):
    # Geant4's GDML writer appends the object's address to a name, and its reader strips it again.
    return _POINTER.sub("", name) if name else name


@dataclass
class Node:
    tag: str
    attrib: Dict[str, str]
    line: int
    children: List["Node"] = field(default_factory=list)

    def all(self, *tags):
        return [child for child in self.children if child.tag in tags]

    def first(self, *tags):
        found = self.all(*tags)
        return found[0] if found else None


def parse(path) -> Node:
    """The document as a tree with line numbers."""
    root = Node("", {}, 0)
    stack = [root]
    parser = xml.parsers.expat.ParserCreate()

    def start(tag, attrib):
        node = Node(tag, attrib, parser.CurrentLineNumber)
        stack[-1].children.append(node)
        stack.append(node)

    def end(_tag):
        stack.pop()

    parser.StartElementHandler = start
    parser.EndElementHandler = end
    try:
        with open(path, "rb") as handle:
            parser.ParseFile(handle)
    except (xml.parsers.expat.ExpatError, OSError) as error:
        raise MaterialsError([_problem(path, getattr(error, "lineno", 0), f"cannot be read as XML: {error}")]) from error
    return root.children[0]


def _problem(path, line, message):
    return Problem("unreadable", os.path.basename(path), line, "", message)


def _material_blocks(root: Node, path):
    if root.tag not in ROOTS:
        raise MaterialsError([_problem(path, root.line, f"has the root element <{root.tag}>, not one of "
                                                        f"{', '.join('<' + r + '>' for r in ROOTS)}")])
    return [root] if root.tag == "materials" else root.all("materials")


def _read_defines(root: Node, constants, defs, path):
    for block in root.all("define"):
        for node in block.children:
            if node.tag in ("constant", "quantity", "variable") and "name" in node.attrib and "value" in node.attrib:
                try:
                    constants[_strip(node.attrib["name"])] = quantity(node.attrib["value"], node.attrib.get("unit"), constants)
                except ValueError:
                    pass  # geometry constants may use what this reader does not know; a material using one fails by name


def _read_isotope(node, constants, defs, path, isotopes):
    atom = node.first("atom")
    try:
        isotopes[_strip(node.attrib["name"])] = (int(quantity(node.attrib["Z"], None, constants)),
                                                 quantity(atom.attrib["value"], atom.attrib.get("unit"), constants))
    except (KeyError, AttributeError, ValueError) as error:
        defs.problem("bad_value", path, node.line, node.attrib.get("name", ""), f"cannot read the isotope: {error}")


def _read_element(node, constants, defs, path, isotopes, elements):
    name = _strip(node.attrib.get("name", ""))
    atom = node.first("atom")
    try:
        if atom is not None:
            z = int(quantity(node.attrib["Z"], None, constants))
            a = quantity(atom.attrib["value"], atom.attrib.get("unit"), constants)
        else:
            parts = [(isotopes[_strip(f.attrib["ref"])], quantity(f.attrib["n"], None, constants)) for f in node.all("fraction")]
            total = sum(n for _, n in parts)
            z = parts[0][0][0]
            a = sum(iso[1] * n for iso, n in parts) / total
            defs.notes.append(f"{os.path.basename(path)}:{node.line}: element {name}: isotopes flattened to A = {a:g}")
    except (KeyError, IndexError, ValueError, ZeroDivisionError) as error:
        defs.problem("bad_value", path, node.line, name, f"cannot read the element: {error}")
        return
    known = defs.nist.element_by_z(z)
    elements[name] = Element(known.symbol if known else node.attrib.get("formula", name), z, a)


def _value(node, constants, defs, path, name):
    """A <D>, <T>, <P> or <MEE> child, in base units; None after recording a problem."""
    try:
        if "ref" in node.attrib and "value" not in node.attrib:
            return quantity(_strip(node.attrib["ref"]), None, constants)
        return quantity(node.attrib["value"], node.attrib.get("unit"), constants)
    except (KeyError, ValueError) as error:
        defs.problem("bad_value", path, node.line, name, f"cannot read <{node.tag}>: {error}")
        return None


def _read_material(node, constants, defs, path, elements):
    name = _strip(node.attrib.get("name", ""))
    definition = Definition(name=name, file=path, line=node.line, local_elements=elements,
                            state=node.attrib.get("state") or None)
    if definition.state == "unknown":
        definition.state = None
    density = node.first("D")
    if density is None:
        density = node.first("d")
        if density is not None:
            definition.lowercase_d_line = density.line
    if density is not None:
        definition.density = _value(density, constants, defs, path, name)
    for tag, attribute in (("T", "temperature_K"), ("P", "pressure_Pa"), ("MEE", "mee_eV")):
        child = node.first(tag)
        if child is not None:
            setattr(definition, attribute, _value(child, constants, defs, path, name))
    atom = node.first("atom")
    if atom is not None:
        if "Z" not in node.attrib:
            defs.problem("bad_value", path, node.line, name, "has <atom> but no Z")
        else:
            try:
                z = int(quantity(node.attrib["Z"], None, constants))
                a = quantity(atom.attrib["value"], atom.attrib.get("unit"), constants)
                known = defs.nist.element_by_z(z)
                definition.exact = [ElementFraction(known.symbol if known else name, z, a, 1.)]
            except (KeyError, ValueError) as error:
                defs.problem("bad_value", path, atom.line, name, f"cannot read <atom>: {error}")
    for child in node.all("fraction", "composite"):
        kind = "fraction" if child.tag == "fraction" else "atoms"
        try:
            n = quantity(child.attrib["n"], None, constants)
            ref = _strip(child.attrib["ref"])
        except (KeyError, ValueError) as error:
            defs.problem("bad_value", path, child.line, name, f"cannot read <{child.tag}>: {error}")
            continue
        definition.components.append(Component(kind, ref, n, child.line))
        if kind == "atoms" and ref.startswith("G4_"):
            defs.notes.append(f"{os.path.basename(path)}:{child.line}: {name}: <composite ref=\"{ref}\"> read as the "
                              "element; Geant4 itself stops on this")
    if definition.exact and definition.components:
        defs.problem("bad_value", path, node.line, name, "has both <atom> and <fraction> or <composite>")
    defs.add(definition)


def read_definitions(path, defs):
    """Add every <material> of the file to a DefinitionSet."""
    root = parse(path)
    blocks = _material_blocks(root, path)
    constants: Dict[str, float] = {}
    _read_defines(root, constants, defs, path)
    isotopes: Dict[str, tuple] = {}
    elements: Dict[str, Element] = {}
    for block in blocks:
        for node in block.children:
            if node.tag == "isotope":
                _read_isotope(node, constants, defs, path, isotopes)
            elif node.tag == "element":
                _read_element(node, constants, defs, path, isotopes, elements)
        for node in block.all("material"):
            _read_material(node, constants, defs, path, elements)


@dataclass
class VolumeMaterial:
    material: str
    file: str
    line: int


def read_structure(path) -> Dict[str, VolumeMaterial]:
    """Volume name to material name, from the volumes of <structure>."""
    root = parse(path)
    out: Dict[str, VolumeMaterial] = {}
    for block in root.all("structure"):
        for volume in block.all("volume"):
            reference = volume.first("materialref")
            if reference is not None and "name" in volume.attrib and "ref" in reference.attrib:
                out[_strip(volume.attrib["name"])] = VolumeMaterial(_strip(reference.attrib["ref"]), path, reference.line)
    return out
