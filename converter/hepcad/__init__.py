# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0
# Author: Sandro Wenzel <sandro.wenzel@cern.ch>
# Since: 2026-08

"""The CSG path of the CAD -> TGeo converter: recognise a leaf solid as ROOT CSG, prove, emit."""

from pathlib import Path as _Path

_here = _Path(__file__).parent
# the one version file of HEPCad (the top-level VERSION is a symlink to it), then the Python pre-release tag
__version__ = (_here / "VERSION").read_text().strip() + (_here / "PRERELEASE").read_text().strip()
