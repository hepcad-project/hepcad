// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// Surface lists for the core tests, built without the TGeo solid.
#ifndef HEPCAD_CORE_TEST_SURFACEFIXTURES_H
#define HEPCAD_CORE_TEST_SURFACEFIXTURES_H

#include "hepcad/core/BoundedSurface.h"

#include <stdexcept>
#include <string>

namespace hepcad::surface::test
{

/// A box of six planar faces centred at \a centre, leaving out face \a skip; the faces of the TGeo test fixture.
inline SurfaceList makeCoreBox(double hx, double hy, double hz, int skip = -1, const Vec3& centre = {0., 0., 0.})
{
  struct Face {
    Vec3 origin, axisU, axisV;
    double extentU, extentV;
  };
  const Face faces[6] = {{{hx, -hy, -hz}, {0., 1., 0.}, {0., 0., 1.}, 2. * hy, 2. * hz},
                         {{-hx, -hy, -hz}, {0., 0., 1.}, {0., 1., 0.}, 2. * hz, 2. * hy},
                         {{-hx, hy, -hz}, {0., 0., 1.}, {1., 0., 0.}, 2. * hz, 2. * hx},
                         {{-hx, -hy, -hz}, {1., 0., 0.}, {0., 0., 1.}, 2. * hx, 2. * hz},
                         {{-hx, -hy, hz}, {1., 0., 0.}, {0., 1., 0.}, 2. * hx, 2. * hy},
                         {{-hx, -hy, -hz}, {0., 1., 0.}, {1., 0., 0.}, 2. * hy, 2. * hx}};
  SurfaceList surfaces;
  for (int i = 0; i < 6; ++i) {
    if (i == skip) {
      continue;
    }
    const auto& f = faces[i];
    auto face = std::make_shared<PlanarBoundedSurface>();
    std::string error;
    if (!face->initialize(f.origin + centre, f.axisU, f.axisV,
                          {{0., 0.}, {f.extentU, 0.}, {f.extentU, f.extentV}, {0., f.extentV}}, {}, error)) {
      throw std::runtime_error(error);
    }
    surfaces.push_back(face);
  }
  return surfaces;
}

} // namespace hepcad::surface::test

#endif
