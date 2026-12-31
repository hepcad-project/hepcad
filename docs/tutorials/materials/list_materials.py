#!/usr/bin/env python3

# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Loads a DD4hep compact file and prints the material of each placed volume, as DD4hep built it.

Usage: python3 list_materials.py <compact.xml>   (needs DD4hep's Python and the HEPCad library)
"""
import sys

import dd4hep
import ROOT

detector = dd4hep.Detector.getInstance()
detector.fromXML(sys.argv[1])
materials = {}
nodes = ROOT.TGeoIterator(detector.worldVolume().ptr())
node = nodes.Next()
while node:
    volume = node.GetVolume()
    if not volume.IsAssembly():
        materials.setdefault(volume.GetName(), volume.GetMaterial())
    node = nodes.Next()
print(f"{'volume':12} {'material':14} {'g/cm3':>6} {'X0 cm':>7}")
for name, material in sorted(materials.items()):
    print(f"{name:12} {material.GetName():14} {material.GetDensity():6.3f} {material.GetRadLen():7.3f}")
