# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The bounding box a part becomes without --mesh: its triangles face outward, and a scan enters it at its near face."""

import os
import subprocess
import sys
import tempfile
import unittest

import numpy as np

try:
    from OCC.Core.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCC.Core.gp import gp_Pnt
    HAVE_OCC = True
except ImportError:
    HAVE_OCC = False

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
CONVERTER = os.path.join(REPO, "converter", "hepcad", "convert.py")
BRACKETS = os.path.join(REPO, "examples", "models", "make_brackets.py")

# The ray of each scan through the base plate's box (200 x 140 x 12 mm, its corner at the origin), and the vacuum in
# cm before it enters: from 2 cm below the plate up, and from 2 cm above it down, at a point clear of everything else.
SCANS = (((1.5, 2.5, -2.), (0., 0., 1.), 2.), ((1.5, 2.5, 3.2), (0., 0., -1.), 2.))

SCAN_HELPER = r"""
#include "hepcad/tgeo/Scan.h"
#include "hepcad/tgeo/SceneBuilder.h"
#include "TGeoManager.h"
#include "TGeoMaterial.h"
#include "TGeoMedium.h"
#include "TGeoNode.h"
#include "TGeoVolume.h"
#include <string>
#include <vector>

/// The converted folder in a vacuum world of its own, scanned along (origin, direction): node names and lengths.
std::vector<std::pair<std::string, double>> hepcadBoxScan(const char* folder, double x, double y, double z,
                                                         double u, double v, double w, double length)
{
  delete gGeoManager;
  new TGeoManager("boxes", "the bounding boxes of the brackets");
  auto* vacuum = new TGeoMedium("Vacuum", 1, new TGeoMaterial("Vacuum", 0., 0., 0.));
  TGeoVolume* world = gGeoManager->MakeBox("world", vacuum, 50., 50., 50.);
  gGeoManager->SetTopVolume(world);
  hepcad::SceneBuildOptions options;
  options.medium = [vacuum](const hepcad::SceneMaterial& material) {
    TGeoMedium* medium = hepcad::makeMedium(material);
    return medium != nullptr ? medium : vacuum;
  };
  world->AddNode(hepcad::loadScene(folder, options).built.top, 1);
  gGeoManager->CloseGeometry();
  const double origin[3] = {x, y, z}, direction[3] = {u, v, w};
  std::vector<std::pair<std::string, double>> out;
  for (const auto& step : hepcad::scanRay(*gGeoManager, origin, direction, length).steps) {
    out.emplace_back(step.node->GetName(), step.length);
  }
  delete gGeoManager;
  return out;
}
"""


def _outward(triangles):
    """Whether each triangle's normal (by its winding) points away from the centre of the box."""
    corners = triangles.reshape(-1, 3, 3)
    centre = corners.reshape(-1, 3).mean(axis=0)
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    return np.einsum("ij,ij->i", normals, corners.mean(axis=1) - centre) > 0.


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class Winding(unittest.TestCase):
    def test_every_triangle_of_the_box_faces_outward(self):
        from hepcad import convert
        triangles = convert.triangulate_asbbox(BRepPrimAPI_MakeBox(gp_Pnt(1., 2., 3.), gp_Pnt(4., 6., 8.)).Shape(), 0.1)
        self.assertEqual(triangles.shape, (12, 9))
        self.assertTrue(_outward(triangles).all(), _outward(triangles))


@unittest.skipUnless(HAVE_OCC, "needs pythonOCC")
class Scan(unittest.TestCase):
    """The bracket assembly converted without --mesh, every part a box, scanned through the base plate in ROOT."""

    @classmethod
    def setUpClass(cls):
        try:
            from hepcad import runtime
            runtime.load()
            import ROOT
        except (ImportError, RuntimeError) as error:
            raise unittest.SkipTest(f"needs ROOT and the HEPCad runtime: {error}")
        if not hasattr(ROOT, "hepcadBoxScan") and not ROOT.gInterpreter.Declare(SCAN_HELPER):
            raise RuntimeError("cling could not compile the scan helper")
        cls.scan = staticmethod(ROOT.hepcadBoxScan)
        cls.temporary = tempfile.TemporaryDirectory(prefix="hepcad_bbox_fallback")
        cls.folder = os.path.join(cls.temporary.name, "boxes")
        step = os.path.join(cls.temporary.name, "brackets.step")
        subprocess.run([sys.executable, BRACKETS, step], check=True, capture_output=True, timeout=300)
        cls.result = subprocess.run([sys.executable, CONVERTER, step, "--output-folder", cls.folder, "--jobs", "1"],
                                    capture_output=True, text=True, timeout=900)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_a_scan_enters_the_box_at_its_near_face(self):
        self.assertEqual(self.result.returncode, 0, self.result.stdout[-2000:] + self.result.stderr[-2000:])
        for origin, direction, before in SCANS:
            steps = [(str(name), length) for name, length in self.scan(self.folder, *origin, *direction, 5.2)]
            self.assertEqual([name.rsplit("_", 1)[0] for name, _ in steps[:2]], ["world", "baseplate"], steps)
            self.assertAlmostEqual(steps[0][1], before, places=6, msg=steps)
            self.assertAlmostEqual(steps[1][1], 1.2, places=6, msg=steps)


if __name__ == "__main__":
    unittest.main()
