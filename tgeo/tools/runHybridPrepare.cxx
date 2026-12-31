// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// hepcad-hybrid-prepare: the hybrid preparation of a converted folder, one hybrid_<part>.bin per part, on bvh v2.
// Parts run on threads, the dearest first, and idle threads help; the table and the report keep part order.

#include "HybridPrepare.h"

#include "TError.h"
#include "TGeoManager.h"
#include "TROOT.h"

#include <nlohmann/json.hpp>

#include <atomic>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>

namespace fs = std::filesystem;
namespace hp = hepcad::prepare;

namespace
{
const char* kUsage =
  "Usage: hepcad-hybrid-prepare <converted folder> [part ...] [options]\n"
  "  Writes hybrid_<part>.bin beside each hybridmesh_<part>.bin of the folder, or of the parts named.\n"
  "  --parts <file>       also prepare the parts named in <file>, one per line\n"
  "  --match <text>       without part names: only the parts whose name contains <text>\n"
  "  --jobs <n>           threads; those without a part help the others (default: the cores this process may use)\n"
  "  --threshold <x>      exact candidates per query above which auto takes the hybrid (default 2.2)\n"
  "  --report <file>      the per-part report (default <folder>/hybrid_prepare.json)\n"
  "  --compare-recovered  also report how many triangles the nearest-patch recovery gives the converter's face\n"
  "A part that gets no sidecar loses the one an earlier run left; a stopped run leaves the parts it did not reach.\n"
  "Exit: 0 when every part is prepared or keeps its exact solid, 1 when a part fails, 2 on a usage error.\n";

const char* statusName(hp::Result::Status status)
{
  switch (status) {
    case hp::Result::Written:
      return "written";
    case hp::Result::KeptExact:
      return "exact";
    case hp::Result::Failed:
      break;
  }
  return "failed";
}

nlohmann::json reportOf(const hp::Part& part, const hp::Result& result)
{
  nlohmann::json entry = {{"part", part.name},
                          {"status", statusName(result.status)},
                          {"cpu_seconds", result.cpuSeconds},
                          {"build_seconds", result.buildSeconds}};
  if (!result.reason.empty()) {
    entry["reason"] = result.reason;
  }
  if (result.status == hp::Result::Written) {
    const auto& p = result.preference;
    entry["sidecar_sha256"] = result.sidecarSha256;
    entry["patches"] = result.patches;
    entry["triangles"] = result.triangles;
    entry["auto"] = p.preferExact ? "exact" : "hybrid";
    entry["queries"] = p.queries;
    entry["exact_candidates"] = p.exactCandidates;
    entry["hybrid_candidates"] = p.hybridCandidates;
    entry["hybrid_leaves"] = p.hybridLeaves;
  }
  return entry;
}
} // namespace

int main(int argc, char** argv)
{
  fs::path folder;
  fs::path report;
  std::vector<std::string> names;
  std::string match;
  hp::Settings settings;
  unsigned jobs = 0;
  auto usage = [](const std::string& why) {
    std::cerr << "hepcad-hybrid-prepare: " << why << "\n" << kUsage;
    return 2;
  };
  for (int k = 1; k < argc; ++k) {
    const std::string arg = argv[k];
    const bool hasValue = k + 1 < argc;
    if (arg == "-h" || arg == "--help") {
      std::cout << kUsage;
      return 0;
    } else if (arg == "--compare-recovered") {
      settings.compareRecovered = true;
    } else if (arg == "--threshold" && hasValue) {
      char* end = nullptr;
      settings.threshold = std::strtod(argv[++k], &end);
      if (end == argv[k] || *end != '\0' || !std::isfinite(settings.threshold) || settings.threshold < 0.) {
        return usage(std::string("--threshold takes a number of at least 0, not ") + argv[k]);
      }
    } else if (arg == "--jobs" && hasValue) {
      char* end = nullptr;
      const long n = std::strtol(argv[++k], &end, 10);
      if (end == argv[k] || *end != '\0' || n < 1 || n > 100000) {
        return usage(std::string("--jobs takes a positive number, not ") + argv[k]);
      }
      jobs = unsigned(n);
    } else if (arg == "--match" && hasValue) {
      match = argv[++k];
    } else if (arg == "--report" && hasValue) {
      report = argv[++k];
    } else if (arg == "--parts" && hasValue) {
      std::ifstream list(argv[++k]);
      if (!list) {
        return usage(std::string("cannot read ") + argv[k]);
      }
      for (std::string line; std::getline(list, line);) {
        if (!line.empty()) {
          names.push_back(line);
        }
      }
    } else if (!arg.empty() && arg[0] == '-') {
      return usage("unknown option or missing value: " + arg);
    } else if (folder.empty()) {
      folder = arg;
    } else {
      names.push_back(arg);
    }
  }
  if (folder.empty() || !fs::is_directory(folder)) {
    return usage(folder.empty() ? "no folder given" : folder.string() + " is not a folder");
  }
  if (!names.empty() && !match.empty()) {
    return usage("--match applies only without part names");
  }
  std::vector<std::string> missing;
  const std::vector<hp::Part> parts = hp::findParts(folder, names, match, missing);
  if (!missing.empty()) {
    return usage(folder.string() + " has no hybridmesh_" + missing.front() + ".bin");
  }
  if (report.empty()) {
    report = folder / "hybrid_prepare.json";
  }
  std::ofstream file(report);
  if (!file) {
    std::cerr << "hepcad-hybrid-prepare: cannot write " << report.string() << "\n";
    return 1;
  }
  if (jobs == 0) {
    jobs = hp::defaultJobs();
  }
  ROOT::EnableThreadSafety();
  gErrorIgnoreLevel = kWarning; // no note that the TGeoManager was created
  new TGeoManager("prepare", "prepare");
  std::printf("# %u thread(s) for %zu part(s)\n%s", jobs, parts.size(), hp::tableHeader(settings.threshold).c_str());
  std::fflush(stdout);
  int failures = 0;
  nlohmann::json entries = nlohmann::json::array();
  std::atomic<size_t> finished{0};
  // threads that run out of parts help the parts still running
  hp::BlockHelpers helpers;
  if (jobs > 1) {
    settings.helpers = &helpers;
  }
  helpers.expect(parts.size());
  try {
    hp::runInOrder(
      hp::startOrder(parts), jobs,
      [&](size_t k) {
        hp::Result result = hp::preparePart(parts[k], settings);
        helpers.partDone();
        std::fprintf(stderr, "prepared %zu of %zu: %s, %.1f s\n", ++finished, parts.size(), parts[k].name.c_str(),
                     result.cpuSeconds);
        return result;
      },
      [&](size_t k, const hp::Result& result) {
        std::printf("%s\n", result.row.c_str());
        std::fflush(stdout);
        failures += result.status == hp::Result::Failed;
        entries.push_back(reportOf(parts[k], result));
      },
      [&](const std::atomic<bool>& stop) { helpers.help(stop); });
  } catch (const std::exception& error) {
    std::cerr << "hepcad-hybrid-prepare: stopped: " << error.what() << "\n";
    return 1;
  }
  const nlohmann::json out = {{"kernel_version", hepcad::hybrid::kHybridKernelVersion},
                              {"threshold", settings.threshold},
                              {"jobs", jobs},
                              {"parts", entries}};
  file << out.dump(1) << "\n";
  file.flush();
  if (!file) {
    std::cerr << "hepcad-hybrid-prepare: cannot write " << report.string() << "\n";
    return 1;
  }
  return failures == 0 ? 0 : 1;
}
