// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// HEPCadTessellated's answers on fixed points and rays, recorded before the core split; the split must not change one bit.

#define BOOST_TEST_MODULE Test mesh golden answers
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadTessellated.h"

#include "../../geant4/test/Fixtures.h"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>
#include <string>

using namespace hepcad::test;
using hepcad::HEPCadTessellated;

namespace
{
std::string hex(double value)
{
  char buffer[64];
  std::snprintf(buffer, sizeof(buffer), "%a", value);
  return buffer;
}

/// A box with its first facet turned over after closing, as CheckClosure leaves a flipped facet.
std::unique_ptr<HEPCadTessellated> makeFlippedBox()
{
  auto mesh = std::make_unique<HEPCadTessellated>("flippedBox");
  using V = HEPCadTessellated::Vertex_t;
  const double h = 7.;
  const V c[8] = {V(-h, -h, -h), V(h, -h, -h), V(h, h, -h), V(-h, h, -h), V(-h, -h, h), V(h, -h, h), V(h, h, h), V(-h, h, h)};
  const int quads[6][4] = {{0, 3, 2, 1}, {4, 5, 6, 7}, {0, 1, 5, 4}, {2, 3, 7, 6}, {1, 2, 6, 5}, {0, 4, 7, 3}};
  bool first = true;
  for (const auto& q : quads) {
    if (first) {
      mesh->AddFacet(c[q[0]], c[q[2]], c[q[1]]); // wrong winding: CheckClosure flips it
      first = false;
    } else {
      mesh->AddFacet(c[q[0]], c[q[1]], c[q[2]]);
    }
    mesh->AddFacet(c[q[0]], c[q[2]], c[q[3]]);
  }
  mesh->CloseShape(true, true, false);
  return mesh;
}

/// One line per query: every answer of the mesh at 2000 points, with a fixed direction per point.
std::string record(const HEPCadTessellated& mesh)
{
  std::ostringstream out;
  std::mt19937 engine(20261019);
  std::uniform_real_distribution<double> unit(-1., 1.);
  const double* origin = mesh.GetOrigin();
  const double half[3] = {mesh.GetDX(), mesh.GetDY(), mesh.GetDZ()};
  out << mesh.GetName() << " capacity " << hex(mesh.Capacity()) << "\n";
  for (int i = 0; i < 2000; ++i) {
    double p[3], d[3];
    for (int k = 0; k < 3; ++k) {
      p[k] = origin[k] + 1.3 * half[k] * unit(engine);
      d[k] = unit(engine);
    }
    const double norm = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (double& c : d) {
      c /= norm;
    }
    const bool in = mesh.Contains(p);
    double n[3];
    mesh.ComputeNormal(p, d, n);
    out << i << " " << in << " " << int(mesh.Classify(p, 1.e-9)) << " " << hex(mesh.SafetyExact(p)) << " "
        << hex(mesh.SafetyApprox(p)) << " " << hex(mesh.Safety(p, in)) << " "
        << hex(in ? mesh.DistFromInside(p, d, 3) : mesh.DistFromOutside(p, d, 3)) << " " << hex(n[0]) << " "
        << hex(n[1]) << " " << hex(n[2]) << "\n";
  }
  return out.str();
}

std::string recordAll()
{
  return record(*makeMeshBox("goldenBox", 10., 20., 30.)) + record(*makeMeshPrismTube("goldenPrism", 96, 5., 10., 20.)) +
         record(*makeFlippedBox());
}
} // namespace

BOOST_AUTO_TEST_CASE(AnswersEqualTheGoldenFile)
{
  const std::string now = recordAll();
  if (const char* path = std::getenv("HEPCAD_WRITE_GOLDEN")) {
    std::ofstream(path) << now;
    return;
  }
  std::ifstream in(HEPCAD_GOLDEN_FILE);
  BOOST_REQUIRE(in);
  std::stringstream golden;
  golden << in.rdbuf();
  BOOST_REQUIRE_EQUAL(now.size(), golden.str().size());
  BOOST_CHECK(now == golden.str());
}
