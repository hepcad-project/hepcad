# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""Makes ddsim build its Geant4 geometry with the converter that knows the CAD solids.

In a ddsim steering file:

    import hepcad_ddsim
    hepcad_ddsim.install()

ddsim then does everything as before, except that the action which converts the geometry is
HEPCADDetectorGeometryConstruction in place of Geant4DetectorGeometryConstruction.
"""

STOCK = "Geant4DetectorGeometryConstruction/"
OURS = "HEPCADDetectorGeometryConstruction/"


def replaced(name):
  """The name of the construction action to create in place of `name`."""
  name = str(name)
  return OURS + name[len(STOCK):] if name.startswith(STOCK) else name


def install():
  """Patch DDSim's geometry helper once; calling it again changes nothing."""
  from DDSim.Helper.Geometry import Geometry
  if getattr(Geometry.constructGeometry, "_hepcad", False):
    return
  stock = Geometry.constructGeometry

  def constructGeometry(self, kernel, geant4, *args, **kwargs):
    add = geant4.addDetectorConstruction

    def addDetectorConstruction(name, *a, **k):
      return add(replaced(name), *a, **k)

    geant4.addDetectorConstruction = addDetectorConstruction
    try:
      return stock(self, kernel, geant4, *args, **kwargs)
    finally:
      geant4.addDetectorConstruction = add

  constructGeometry._hepcad = True
  Geometry.constructGeometry = constructGeometry
