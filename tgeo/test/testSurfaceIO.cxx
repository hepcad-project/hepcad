// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The surface solid's shared data: present once closed, kept across a read-back, untouched by closing again.

#define BOOST_TEST_MODULE Test surface data sharing
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "hepcad/core/SurfaceKernels.h"

#include "../../geant4/test/Fixtures.h"

#include "TFile.h"

using namespace hepcad::test;

BOOST_AUTO_TEST_CASE(OnlyAClosedSolidHasData)
{
  SurfaceSolid solid("openTube");
  require(solid.AddCylindricalSurface({0., 0., 0.}, {0., 0., 1.}, {1., 0., 0.}, 10., -20., 20.), "wall rejected");
  BOOST_CHECK(solid.GetSurfaceData() == nullptr);
  solid.CloseShape(false);
  BOOST_CHECK(solid.GetSurfaceData() != nullptr);
}

BOOST_AUTO_TEST_CASE(ReadBackSolidHasDataAndSameAnswers)
{
  const auto original = makeSurfaceTube("ioTube", 5., 10., 20.);
  {
    TFile file("surfaceio.root", "RECREATE");
    file.WriteObject(original.get(), "solid");
  }
  TFile file("surfaceio.root");
  auto* back = file.Get<SurfaceSolid>("solid");
  BOOST_REQUIRE(back != nullptr);
  BOOST_REQUIRE(back->GetSurfaceData() != nullptr);
  const double p[3] = {7., 0.3, 1.}, d[3] = {0.6, 0.8, 0.};
  BOOST_CHECK_EQUAL(back->Safety(p, kTRUE), original->Safety(p, kTRUE));
  BOOST_CHECK_EQUAL(back->DistFromInside(p, d, 3), original->DistFromInside(p, d, 3));
  BOOST_CHECK_EQUAL(back->Contains(p), original->Contains(p));
}

BOOST_AUTO_TEST_CASE(ClosingAgainLeavesSharedDataAlone)
{
  auto solid = makeSurfaceTube("againTube", 5., 10., 20.);
  const auto first = solid->GetSurfaceData();
  const double p[3] = {7., 0.3, 1.}, d[3] = {0.6, 0.8, 0.};
  const double before = hepcad::surface::distanceToOut(*first, p, d, hepcad::surface::kBig);
  solid->CloseShape(false);
  BOOST_CHECK(solid->GetSurfaceData() != first);
  BOOST_CHECK_EQUAL(hepcad::surface::distanceToOut(*first, p, d, hepcad::surface::kBig), before);
  BOOST_CHECK_EQUAL(solid->DistFromInside(p, d, 3), before);
}
