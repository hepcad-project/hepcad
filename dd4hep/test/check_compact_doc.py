#!/usr/bin/env python3
# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Compares docs/COMPACT.md with what HEPCAD_Import_geo.cpp reads: elements, attributes, values and defaults.

Usage: check_compact_doc.py <HEPCAD_Import_geo.cpp> <COMPACT.md>
"""

import re
import sys

# Read by DD4hep itself rather than by the plugin's code.
IMPLICIT = {"detector": {"type": "required", "readout": None}}
REQUIRED = "required"
# A name in _U(...), _Unicode(...) or attribute(..., "...") that every pattern below must account for.
NAME = r'(?:_U|_Unicode)\((\w+)\)|attribute\(\w+, "(\w+)"'


def from_source(text, errors):
    """Element -> attribute -> {"values": set or None, "default": str, None (optional) or REQUIRED}."""
    elements = {"detector": {}, "scene": {}}
    seen = set()

    def add(element, name, values=None, default=None):
        elements.setdefault(element, {})[name] = {"values": values, "default": default}
        seen.add(name)

    for name, default in re.findall(r'attribute\(x_scene, "(\w+)", "([^"]*)"\)', text):
        values = None
        refused = re.search(r'%s=\\"%%s\\" is not one of ([\w, ]+)"' % name, text)
        if refused:
            values = {v.strip() for v in refused.group(1).split(",")}
        elif re.search(r'%s=\\"%%s\\"' % name, text):
            errors.append("the refusal of scene %s= is not worded 'is not one of ...'; update this script" % name)
        if re.search(r'attribute\(x_scene, "%s", "[^"]*"\)\s*[!=]=' % name, text):
            if not re.search(r'attribute\(x_scene, "%s", "false"\) == "true"' % name, text):
                errors.append("scene %s= is compared other than as a flag that is on only for \"true\"" % name)
            values = {"true", "false"}
        add("scene", name, values, default or None)
    for name in re.findall(r'x_scene\.attr<[\w:]+>\(_(?:U|Unicode)\((\w+)\)\)', text):
        add("scene", name, default=REQUIRED)
    # Children of the detector, and the attributes read in the loop over each.
    for child in re.findall(r'x_det\.(?:child|hasChild)\(_(?:U|Unicode)\((\w+)\)', text):
        elements.setdefault(child, {})
        seen.add(child)
    for child, var, body in re.findall(r'xml_coll_t (\w+)\(x_det, _(?:U|Unicode)\((\w+)\)\); \1; \+\+\1\) \{(.*?)\n  \}',
                                       text, re.S):
        child, var = var, child
        seen.add(child)
        for name in re.findall(r'%s\.attr<[\w:]+>\(_(?:U|Unicode)\((\w+)\)\)' % var, body):
            add(child, name, default=REQUIRED)
    # Typed accessors of DD4hep's handles.
    if "x_det.nameStr()" in text:
        add("detector", "name", default=REQUIRED)
    if "x_det.visStr()" in text:
        add("detector", "vis")
    identifier = re.search(r'x_det\.hasAttr\(_U\(id\)\) \? x_det\.id\(\) : (\w+)', text)
    if identifier:
        add("detector", "id", default=identifier.group(1))
    elif "x_det.id()" in text:
        add("detector", "id", default=REQUIRED)
    if re.search(r'x_det\.child\(_U\(sensitive\)\)\)\.typeStr\(\)', text):
        add("sensitive", "type", default=REQUIRED)
    for handle, child in re.findall(r'const xml_dim_t (\w+)\(x_det\.child\(_U\((\w+)\), false\)\)', text):
        seen.add(child)
        for axis, default in sorted(set(re.findall(r'\b%s\.([xyz])\(([^)]*)\)' % handle, text))):
            default = default.strip()
            add(child, axis, default=REQUIRED if not default else re.sub(r"\.0*$", "", default))
    for element, names in IMPLICIT.items():
        for name, default in names.items():
            add(element, name, default=default)
    # The handles' own names, and the names used to look up attributes already counted.
    seen |= {"scene", "sensitive_volume", "id"}
    for match in re.finditer(NAME, text):
        name = match.group(1) or match.group(2)
        if name not in seen:
            errors.append("the plugin reads '%s' in a way this script does not know; update the script" % name)
    return elements


def cells(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def backticked(cell):
    """The backticked words of a cell, or None if it has none."""
    words = re.findall(r"`([^`]*)`", cell)
    return set(words) if words else None


def default_of(cell):
    if cell == REQUIRED:
        return REQUIRED
    return cell.strip("`") if re.fullmatch(r"`[^`]*`", cell) else None


def from_doc(text):
    """The same mapping as from_source, from the page's tables, and the children that <detector>'s table lists."""
    elements, children = {}, set()
    section = None
    header = None
    for line in text.splitlines():
        heading = re.match(r"## (.*)", line)
        if heading:
            section = re.findall(r"`<(\w+)>`", heading.group(1))
            header = None
            continue
        if not line.startswith("|") or not section:
            header = None if not line.startswith("|") else header
            continue
        row = cells(line)
        if header is None:
            header = row
            continue
        if set(line) <= set("|- "):
            continue
        entry = dict(zip(header, row))
        if "child" in entry:
            children.add(entry["child"].strip("`"))
            continue
        element = entry.get("element", "`%s`" % section[0]).strip("`")
        for name in re.findall(r"`(\w+)`", entry["attribute"]):
            elements.setdefault(element, {})[name] = {"values": backticked(entry["values"]),
                                                      "default": default_of(entry["default"])}
    return elements, children


def compare(code, doc, children, errors):
    for child in sorted((set(code) - {"detector"}) ^ children):
        errors.append("<%s> is %s the children that the page lists under <detector>"
                      % (child, "missing from" if child in code else "not read by the plugin, but among"))
    for element in sorted(set(code) | set(doc)):
        if element not in doc:
            errors.append("<%s> is read by the plugin but not documented" % element)
            continue
        if element not in code:
            errors.append("<%s> is documented but not read by the plugin" % element)
            continue
        for name in sorted(set(code[element]) | set(doc[element])):
            label = "<%s %s=...>" % (element, name)
            if name not in doc[element]:
                errors.append(label + " is read by the plugin but not documented")
                continue
            if name not in code[element]:
                errors.append(label + " is documented but not read by the plugin")
                continue
            ours, theirs = code[element][name], doc[element][name]
            if ours["values"] != theirs["values"] and (ours["values"] is not None or element == "scene"):
                errors.append(label + ": the plugin takes %s, the page says %s"
                              % (sorted(ours["values"] or []), sorted(theirs["values"] or [])))
            if (ours["default"] is not None or theirs["default"] == REQUIRED) and ours["default"] != theirs["default"]:
                errors.append(label + ": the plugin's default is %r, the page's %r" % (ours["default"], theirs["default"]))


def main(argv):
    if len(argv) != 3:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    with open(argv[1], encoding="utf-8") as source, open(argv[2], encoding="utf-8") as page:
        source_text, page_text = source.read(), page.read()
    errors = []
    code = from_source(source_text, errors)
    if len(code.get("scene", {})) < 10 or len(code) < 6:
        errors.append("the source patterns found too little; update this script with the parser")
    doc, children = from_doc(page_text)
    compare(code, doc, children, errors)
    # The order in which the rotation's angles are applied, as the page states it.
    order = re.search(r"RotationZYX\(x_rot\.(\w)\([^)]*\), x_rot\.(\w)\([^)]*\), x_rot\.(\w)\(", source_text)
    stated = "`RotationZYX(%s)`" % ", ".join(order.groups()) if order else None
    if stated is None or stated not in page_text:
        errors.append("the page does not state the rotation as the plugin builds it, %s" % stated)
    for error in errors:
        print("error:", error)
    if errors:
        print("%d errors" % len(errors))
        return 1
    print("%d elements, %d attributes compared" % (len(code), sum(len(a) for a in code.values())))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
