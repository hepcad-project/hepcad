// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The converter's standard materials library as Geant4 builds it from its GDML, against its fixed references.

#define BOOST_TEST_MODULE Test materials library
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "G4GDMLParser.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4SystemOfUnits.hh"

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace
{
const std::string kFolder = HEPCAD_MATERIALS_LIBRARY;

/// The rows of a csv file of the library, without comment lines and header, as cells.
std::vector<std::vector<std::string>> rows(const std::string& name)
{
  std::ifstream in(kFolder + "/" + name);
  BOOST_REQUIRE_MESSAGE(in, "cannot open " << kFolder << "/" << name);
  std::vector<std::vector<std::string>> out;
  std::string line;
  bool header = true;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    if (header) {
      header = false;
      continue;
    }
    std::vector<std::string> cells;
    std::stringstream stream(line);
    std::string cell;
    while (std::getline(stream, cell, ',')) {
      cells.push_back(cell);
    }
    out.push_back(cells);
  }
  return out;
}

/// Reads the library once, as Geant4 builds it.
struct Library {
  Library()
  {
    G4GDMLParser parser;
    parser.Read(kFolder + "/standard.gdml", false);
  }
};

double percent(double value, double reference) { return 100. * std::abs(value / reference - 1.); }
} // namespace

BOOST_FIXTURE_TEST_CASE(every_entry_within_its_tolerance, Library)
{
  // entry, density_g_cm3, reference, x0_g_cm2, x0_tolerance_percent, lambda_g_cm2, lambda_tolerance_percent
  const auto references = rows("standard_reference.csv");
  BOOST_TEST(references.size() == 29u);
  for (const auto& row : references) {
    BOOST_REQUIRE_EQUAL(row.size(), 7u);
    const std::string& name = row[0];
    BOOST_TEST_CONTEXT(name)
    {
      const G4Material* material = G4Material::GetMaterial(name, false);
      BOOST_TEST(material != nullptr);
      if (material == nullptr) {
        continue;
      }
      const double density = material->GetDensity() / (g / cm3);
      const double x0 = material->GetRadlen() / cm * density;               // g/cm2
      const double lambda = material->GetNuclearInterLength() / cm * density; // g/cm2
      BOOST_TEST(percent(density, std::stod(row[1])) < 1e-4);
      BOOST_TEST(percent(x0, std::stod(row[3])) < std::stod(row[4]));
      BOOST_TEST(percent(lambda, std::stod(row[5])) < std::stod(row[6]));
    }
  }
}

BOOST_AUTO_TEST_CASE(nist_references_are_geant4s)
{
  for (const auto& row : rows("standard_reference.csv")) {
    if (row[2].rfind("nist:", 0) != 0) {
      continue;
    }
    BOOST_TEST_CONTEXT(row[0])
    {
      const G4Material* nist = G4NistManager::Instance()->FindOrBuildMaterial(row[2].substr(5));
      BOOST_TEST(nist != nullptr);
      if (nist != nullptr) {
        const double density = nist->GetDensity() / (g / cm3);
        BOOST_TEST(percent(nist->GetRadlen() / cm * density, std::stod(row[3])) < 1e-3);
        BOOST_TEST(percent(nist->GetNuclearInterLength() / cm * density, std::stod(row[5])) < 1e-3);
      }
    }
  }
}
