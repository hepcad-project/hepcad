# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The hybrid preparation of a converted folder, which the runtime's hepcad-hybrid-prepare does, not the converter."""

from pathlib import Path


def needs_preparation(folder):
    """True when the folder holds a per-face mesh for the hybrid."""
    return any(Path(folder).glob("hybridmesh_*.bin"))


def hint(folder):
    """What to run so that the parts of `folder` get their hybrid solids."""
    return (f"The hybrid solids are prepared by the HEPCad runtime: run hepcad-hybrid-prepare {folder}; "
            "parts without hybrid_*.bin keep their exact solid.")
