// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// A flat-CSG shape loaded from a converter's sidecar answers Contains as its Contains_Loop twin does, and a cell that
// reaches past its declared box makes them disagree. The sidecars are written by data/make_flat_fixtures.py.

#define BOOST_TEST_MODULE Test flat-CSG twin parity
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/tgeo/HEPCadFlatCSG.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"

#include <algorithm>
#include <array>
#include <limits>
#include <random>
#include <string>

namespace
{

struct Parity {
  int points = 0;
  int disagreements = 0;
  int inside = 0;
};

/// Contains against Contains_Loop at max(4000, 500 per cell) points of the cell boxes' union grown by its own size.
Parity twinParity(const hepcad::HEPCadFlatCSG& shape)
{
  std::array<double, 3> lo, hi;
  lo.fill(std::numeric_limits<double>::infinity());
  hi.fill(-std::numeric_limits<double>::infinity());
  for (int cell = 0; cell < shape.GetNcells(); ++cell) {
    double cellLo[3], cellHi[3];
    shape.GetCellBBox(cell, cellLo, cellHi);
    for (int axis = 0; axis < 3; ++axis) {
      lo[axis] = std::min(lo[axis], cellLo[axis]);
      hi[axis] = std::max(hi[axis], cellHi[axis]);
    }
  }
  Parity parity;
  parity.points = std::max(4000, 500 * shape.GetNcells());
  std::mt19937_64 random(7771);
  std::uniform_real_distribution<double> unit(0., 1.);
  for (int i = 0; i < parity.points; ++i) {
    double point[3];
    for (int axis = 0; axis < 3; ++axis) {
      const double centre = 0.5 * (lo[axis] + hi[axis]), half = hi[axis] - lo[axis];
      point[axis] = centre - half + 2. * half * unit(random);
    }
    const bool accelerated = shape.Contains(point);
    parity.inside += accelerated ? 1 : 0;
    parity.disagreements += accelerated != shape.Contains_Loop(point) ? 1 : 0;
  }
  return parity;
}

std::string fixture(const char* name)
{
  return std::string(HEPCAD_FLAT_FIXTURES) + "/" + name;
}

} // namespace

BOOST_AUTO_TEST_CASE(a_converted_part_answers_as_its_twin)
{
  hepcad::HEPCadFlatCSG shape("lcone");
  BOOST_REQUIRE(hepcad::LoadFlatCSG(fixture("flatcsg_lcone.bin"), shape));
  shape.CloseShape();
  BOOST_REQUIRE(shape.IsClosed());
  BOOST_CHECK_EQUAL(shape.GetNcells(), 2);
  const Parity parity = twinParity(shape);
  BOOST_CHECK_GT(parity.inside, 0);
  BOOST_CHECK_EQUAL(parity.disagreements, 0);
}

// A debug build's CloseShape asserts on such a cell before it can be measured, so the case is disabled there.
#ifdef NDEBUG
BOOST_AUTO_TEST_CASE(a_cell_past_its_box_makes_the_twins_disagree)
#else
BOOST_AUTO_TEST_CASE(a_cell_past_its_box_makes_the_twins_disagree, *boost::unit_test::disabled())
#endif
{
  hepcad::HEPCadFlatCSG shape("lconeOutOfBox");
  BOOST_REQUIRE(hepcad::LoadFlatCSG(fixture("flatcsg_lcone_out_of_box.bin"), shape));
  shape.CloseShape();
  const Parity parity = twinParity(shape);
  BOOST_CHECK_GT(parity.inside, 0);
  BOOST_CHECK_GT(parity.disagreements, 0);
}
