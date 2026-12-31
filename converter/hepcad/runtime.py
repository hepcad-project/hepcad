# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The HEPCad runtime that the converter loads into ROOT: the TGeo library of a HEPCad installation.

An installed converter uses the installation it belongs to: the prefix of `<prefix>/python/hepcad` (CMake's install)
or of `<prefix>/lib*/python3.X/site-packages/hepcad` (pip's), when that prefix holds the library. A converter run from
a source tree uses `$HEPCAD_ROOT`, else the installation whose package config,
`<prefix>/lib*/cmake/HEPCad/HEPCadConfig.cmake`, lies on `$CMAKE_PREFIX_PATH`. The library must be built against the
ROOT the converter runs with.
"""

import os
import sys
from pathlib import Path

LIBRARY = "libHEPCadTGeo.so"
_LOADED = []


def _library_in(prefix):
    """The TGeo library of the installation at `prefix`, or None."""
    for folder in ("lib64", "lib"):
        candidate = Path(prefix) / folder / LIBRARY
        if candidate.is_file():
            return candidate
    return None


def _own_prefix(package):
    """The installation prefix of the package folder `package`, from its layout, or None for a source tree."""
    if package.parent.name == "python":
        return package.parents[1]
    if package.parent.name == "site-packages" and package.parents[2].name.startswith("lib"):
        return package.parents[3]
    return None


def prefix():
    """The prefix of the HEPCad installation the converter uses; RuntimeError if there is none."""
    own = _own_prefix(Path(__file__).resolve().parent)
    if own is not None and _library_in(own) is not None:
        if os.environ.get("HEPCAD_ROOT") and Path(os.environ["HEPCAD_ROOT"]).resolve() != own.resolve():
            print(f"  [note] the converter installed in {own} uses its own runtime, not HEPCAD_ROOT="
                  f"{os.environ['HEPCAD_ROOT']}", file=sys.stderr)
        return own
    if os.environ.get("HEPCAD_ROOT"):
        root = Path(os.environ["HEPCAD_ROOT"])
        if _library_in(root) is None:
            raise RuntimeError(f"HEPCAD_ROOT={root} holds no lib/{LIBRARY} or lib64/{LIBRARY}")
        return root
    for entry in filter(None, os.environ.get("CMAKE_PREFIX_PATH", "").split(os.pathsep)):
        for config in sorted(Path(entry).glob("lib*/cmake/HEPCad/HEPCadConfig.cmake")):
            if _library_in(config.parents[3]) is not None:
                return config.parents[3]
    raise RuntimeError(f"no HEPCad installation with {LIBRARY}: set HEPCAD_ROOT to one, or put its prefix on "
                       "CMAKE_PREFIX_PATH")


def _mapped_copies():
    """The files named libHEPCadTGeo.so that this process has mapped, resolved."""
    try:
        with open("/proc/self/maps") as maps:
            return {str(Path(line.split()[-1]).resolve()) for line in maps if line.rstrip().endswith("/" + LIBRARY)}
    except OSError:
        return set()


def load():
    """Load the TGeo library and put its headers on Cling's include path, once; returns the prefix.

    A process that already holds another copy of the library, through a rootmap or an earlier load, is an error,
    since its code and these headers would not belong together.
    """
    import ROOT
    if _LOADED:
        return _LOADED[0]
    root = prefix()
    library = _library_in(root)
    if ROOT.gSystem.Load(str(library)) < 0:
        raise RuntimeError(f"ROOT could not load {library}; it must be built against ROOT {ROOT.gROOT.GetVersion()}")
    others = _mapped_copies() - {str(library.resolve())}
    if others:
        raise RuntimeError(f"this process holds another {LIBRARY} ({', '.join(sorted(others))}) beside {library}")
    ROOT.gInterpreter.AddIncludePath(str(root / "include"))
    _LOADED.append(root)
    return root
