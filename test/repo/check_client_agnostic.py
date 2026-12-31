#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Fail when the tracked tree names a project that uses the library, or one of its models or parts.

Usage: check_client_agnostic.py <source tree>

It searches every tracked path, the content of every tracked file and the target of every tracked link (git ls-files)
for the names below, in any case. With $HEPCAD_TEST_MODELS set, it also searches for the part-name patterns of the
private test models, in $HEPCAD_TEST_MODELS/tree-patterns/. A match inside a span of the allow list is not a hit.
Compressed content, such as the zlib blocks of a ROOT file, is not searched. Exits 0 when there is no hit, 1 with the
hits listed, and 77 (skipped) when the tree is not the top of a git checkout or git is missing.
"""
import base64
import os
import re
import subprocess
import sys


def decoded(*chunks):
    return base64.b64decode("".join(chunks)).decode()


# The names, base64-encoded so that the tree does not spell them: one per line, "<flags> <regex>", flags "i" for any
# case and "c" for this case only, which catches a name capitalised inside an identifier.
NAMES = decoded(
    "aSBhbGljZSg/PCFbYS16XWFsaWNlKQppIGlyaXMKaSBvWy1fIF0/dG9mKD88IVthLXpdb1stXyBddG9mKSg/PCFbYS16XW90b2Yp"
    "KD8hW2Etel0pCmkgbWxbLV8gXT92NSg/PCFbYS16XW1sWy1fIF12NSkoPzwhW2Etel1tbHY1KQppIGZjYyg/PCFbYS16XWZjYykK"
    "aSBvMig/PCFbYS16MC05XW8yKSg/IVswLTldKQpjIEFMSUNFKD88PVthLXpdQUxJQ0UpfEFsaWNlKD88PVthLXpdQWxpY2UpCmMg"
    "KD86W29PXVstX10/VE9GfFtvT11Ub2YpKD89W0EtWl0pfCg/OltvT11UT0Z8T1RvZikoPzw9W2Etel1bb09dVE9GfFthLXpdT1Rv"
    "ZikKYyBNTFstXyBdP3Y1KD86KD88PVthLXpdTUxbLV8gXXY1KXwoPzw9W2Etel1NTHY1KSkKYyBGKD86Q0N8Y2MpKD88PVthLXpd"
    "Ri4uKQpjIE8yKD88PVthLXpdTzIpKD89W0EtWl9dKQ==")

# The allow list: (files, allowed spans, reason). A match inside an allowed span of a file that the first regex
# matches is not a hit. The spans are exact names, base64-encoded like NAMES, and match in their own case only.
ALLOW = [
    (r"^(NOTICE|docs/UPSTREAM\.md)$", decoded(
        "QWxpY2VPMkdyb3VwfEFsaWNlTzJ8TzJUZXNzZWxsYXRlZHxcYk8yXGI="),
     "provenance: the code was first written in another project, Apache-2.0 attribution"),
    (r".", decoded(
        "XGJPMlNTXGJ8XGJPMkZMVENTR1xi"),
     "the sidecar file magics, kept for file compatibility until 1.0"),
    (r"^tgeo/src/OldNames\.cxx$|^tgeo/test/data/old-names\.root$", decoded(
        "bzI6OmNhZDo6KE8yQlZIU3VyZmFjZVNvbGlkfE8yRmxhdENTR3xPMkJWSEFzc2VtYmx5fEJWSFN1cmZhY2VSZWNvcmR8QlZIU3Vy"
        "ZmFjZUN1cnZlUmVjb3JkfEZsYXRDU0dDZWxsfEZsYXRDU0dIYWxmc3BhY2UpXGJ8bzI6OmJhc2U6Ok8yVGVzc2VsbGF0ZWRcYg=="),
     "the old class names, aliases kept for file compatibility until 1.0"),
    (r"^(README|CHANGELOG)\.md$|^docs/.*\.md$", decoded(
    "QUxJQ0UncyAoc3RhY2t8Q1ZNRlN8Uk9PVHxyZWNpcGUgY29sbGVjdGlvbil8QUxJQ0UgbW9kdWxlc3wvY3ZtZnMvYWxpY2VcLmNl"
    "cm5cLmNofCg/PD1cZC1cZFxkKS1hbGljZVxkKy1cZCtcYnwtLWRlZmF1bHRzIG8yXGI="),
     "a software stack as an install route: a distribution, not a user"),
    (r"^README\.md$", decoded(
        "QUxJQ0UgZXhwZXJpbWVudCBhdCBDRVJOfEFsaWNlTzIgc2ltdWxhdGlvbiBzb2Z0d2FyZXxBTElDRSBSdW4gMyBkZXRlY3RvciBnZW9tZXRyeQ=="),
     "provenance: the README's background names the project the library came from"),
    (r".", decoded(
        "KD88IVtcdy1dKS1PWzAtM3NdXGI="),
     "the compiler's optimisation flag"),
    (r"^converter/hepcad/convert\.py$", decoded(
        "bzI6OmZpZWxkOjpNYWduZXRpY0ZpZWxkXGJ8bzI6OmJhc2U6OkRldGVjdG9yOjppbml0RmllbGRUcmFja2luZ1BhcmFtc1xifE8y"
        "J3MgbG9hZENBREdlb21ldHJ5SG9va1xi"),
     "C++ that the converter writes into geom.C, kept byte for byte so that converted output does not change"),
]

# Tokens that are numbers, not words: hexadecimal floats and integers, and hashes. A name at the start of a hash-like
# token is still a hit.
HEX_NUMBER = re.compile(r"0x[0-9a-fA-F]+(\.[0-9a-fA-F]*)?(p[+-]?\d+)?")
HASH = re.compile(r"\b(?=[0-9a-f]*\d)[0-9a-f]{7,40}\b")

MODES = ("fixed", "ifixed", "regex", "words", "iwords", "quoted", "paths")


def names():
    """The public names as (label, compiled regex, path prefix or None, whether it reads the lowercased text)."""
    found = []
    for line in NAMES.splitlines():
        flags, regex = line.split(" ", 1)
        found.append((regex, re.compile(regex, re.IGNORECASE if flags == "i" else 0), None, False))
    return found


def private_patterns(root):
    """The part-name patterns of the private test models, as names() gives them, one regex per file.

    A file <name>.<mode>.txt holds one pattern per line; mode fixed (verbatim), ifixed (any case), regex, words (whole
    words), iwords (whole words in any case), quoted (verbatim, in examples/ and gaudi/ only) or paths (verbatim)."""
    found = []
    for folder, _, files in os.walk(root, followlinks=True):
        for name in sorted(files):
            parts = name.split(".")
            if parts[-1] != "txt":
                continue
            if len(parts) != 3 or parts[1] not in MODES:
                raise SystemExit(f"{os.path.join(folder, name)}: not <name>.<mode>.txt with a mode of {MODES}")
            mode = parts[1]
            with open(os.path.join(folder, name), encoding="utf-8") as f:
                patterns = [p.rstrip("\n") for p in f if p.rstrip("\n")]
            lower = mode in ("ifixed", "iwords")
            # an any-case literal is lowercased before it is escaped, and reads the lowercased text
            texts = [p if mode == "regex" else re.escape(p.lower() if lower else p) for p in patterns]
            if mode in ("words", "iwords"):
                # \b equals the lookaround next to a word character, and is much faster
                texts = [(r"\b" if re.match(r"\w", p) else r"(?<!\w)") + t
                         + (r"\b" if re.search(r"\w$", p) else r"(?!\w)") for p, t in zip(patterns, texts)]
            if not texts:
                continue
            # one regex per file, the longest pattern first, so that a line is read once per file
            combined = "|".join(f"(?:{t})" for t in sorted(texts, key=len, reverse=True))
            prefixes = ("examples/", "gaudi/") if mode == "quoted" else None
            found.append((name, re.compile(combined), prefixes, lower))
    if not found:
        raise SystemExit(f"$HEPCAD_TEST_MODELS is set but {root} has no patterns")
    return found


def allowed_spans(path, line):
    spans = [m.span() for m in HEX_NUMBER.finditer(line)]
    spans += [(m.start() + 1, m.end()) for m in HASH.finditer(line)]
    for files, regex, _ in ALLOW:
        if re.search(files, path):
            spans += [m.span() for m in re.finditer(regex, line)]
    return spans


def hits_in(path, where, text, patterns):
    """The hits of the patterns in text, which is the path itself when where is "path"."""
    # only the patterns that match somewhere in the text are tried line by line
    lowered = text.lower()
    patterns = [p for p in patterns
                if not (p[2] and not path.startswith(p[2])) and p[1].search(lowered if p[3] else text)]
    hits = []
    for number, (line, lower_line) in enumerate(zip(text.splitlines(), lowered.splitlines()), 1):
        spans = None
        for label, regex, _, lower in patterns:
            for match in regex.finditer(lower_line if lower else line):
                if spans is None:
                    spans = allowed_spans(path, line)
                if not any(a <= match.start() and match.end() <= b for a, b in spans):
                    at = path if where == "path" else f"{path}:{number}"
                    hits.append(f"{where} {at}: [{label}: {match.group(0)}] {line.strip()[:160]}")
                    break
    return hits


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    tree = sys.argv[1]
    try:
        top = subprocess.run(["git", "-C", tree, "rev-parse", "--show-toplevel"], capture_output=True, text=True)
        listing = subprocess.run(["git", "-C", tree, "ls-files", "-z"], capture_output=True)
    except OSError:
        top = listing = None
    if (top is None or top.returncode != 0 or listing.returncode != 0
            or os.path.realpath(top.stdout.strip()) != os.path.realpath(tree)):
        print(f"skipped: {tree} is not the top of a git checkout")
        return 77
    patterns = names()
    models = os.environ.get("HEPCAD_TEST_MODELS")
    if models:
        patterns += private_patterns(os.path.join(models, "tree-patterns"))
    hits = []
    paths = [p for p in listing.stdout.decode().split("\0") if p]
    for path in paths:
        hits += hits_in(path, "path", path, patterns)
        full = os.path.join(tree, path)
        if os.path.islink(full):
            hits += hits_in(path, "link", os.readlink(full), patterns)
        elif os.path.isfile(full):
            with open(full, "rb") as f:
                hits += hits_in(path, "file", f.read().decode("latin-1"), patterns)
    for hit in hits:
        print(hit)
    print(f"{len(paths)} files, {len(patterns)} patterns, {len(hits)} hits")
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main())
