# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""k4run options for the Gaudi test: muons through the example bracket assembly, whose plate is sensitive."""
from Configurables import (EventDataSvc, GeoSvc, SimG4Alg, SimG4HEPCADDetector, SimG4MagneticFieldTool,
                           SimG4SaveTrackerHits, SimG4SingleParticleGeneratorTool, SimG4Svc)
from GaudiKernel.SystemOfUnits import GeV
from k4FWCore import ApplicationMgr, IOSvc
from k4FWCore.parseArgs import parser

parser.add_argument("--compact", required=True, help="compact file of the geometry")
parser.add_argument("--output", default="sim.edm4hep.root", help="EDM4hep file to write")
args = parser.parse_known_args()[0]

io = IOSvc("IOSvc")
io.Output = args.output
io.outputCommands = ["keep *"]

# GeoSvc reads the compact file; its own Geant4 construction is left out because it cannot convert CAD solids.
geo = GeoSvc("GeoSvc", detectors=[args.compact], EnableGeant4Geo=False)

sim = SimG4Svc("SimG4Svc", detector=SimG4HEPCADDetector("SimG4HEPCADDetector"), physicslist="SimG4FtfpBert",
               actions="SimG4FullSimActions", magneticField=SimG4MagneticFieldTool("SimG4MagneticFieldTool", FieldOn=False),
               randomNumbersFromGaudi=False, seedValue=42)

# The assembly sits on the z axis at 50 cm; this cone covers its plate.
gun = SimG4SingleParticleGeneratorTool("Gun", particleName="mu-", energyMin=10 * GeV, energyMax=10 * GeV,
                                       etaMin=2.5, etaMax=5., saveEdm=True)
gun.GenParticles.Path = "GenParticles"

hits = SimG4SaveTrackerHits("SaveCADHits", readoutName="CADHits")
hits.SimTrackHits.Path = "CADHits"

ApplicationMgr(TopAlg=[SimG4Alg("SimG4Alg", outputs=[hits], eventProvider=gun)], EvtSel="NONE", EvtMax=20,
               ExtSvc=[EventDataSvc("EventDataSvc"), geo, sim])
