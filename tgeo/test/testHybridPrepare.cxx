// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid preparation tool on a folder of exact tubes with their per-face meshes.

#define BOOST_TEST_MODULE Test hybrid preparation
#define BOOST_TEST_MAIN
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "SceneFixture.h"

#include "../tools/HybridPrepare.h"

#include "TGeoManager.h"
#include "TROOT.h"

#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <mutex>
#include <set>
#include <stdexcept>
#include <thread>

#include <sys/wait.h>

namespace fs = std::filesystem;
namespace hp = hepcad::prepare;
namespace hy = hepcad::hybrid;

namespace
{
/// A folder of tubes "rod<k>", each with surfaces_ and hybridmesh_ files as the converter writes them.
struct RodFolder {
  fs::path folder;

  explicit RodFolder(const std::string& name, int rods)
  {
    if (gGeoManager == nullptr) {
      ROOT::EnableThreadSafety();
      new TGeoManager("prepare", "prepare");
    }
    folder = fs::temp_directory_path() / ("hepcad_prepare_" + name + "_" + std::to_string(::getpid()));
    fs::create_directories(folder);
    for (int k = 0; k < rods; ++k) {
      addRod("rod" + std::to_string(k), 1. + 0.5 * k, 2. + k, 24 + 8 * k);
    }
  }
  ~RodFolder() { fs::remove_all(folder); }

  /// A tube of \a radius and \a halfLength, its side meshed with \a sides quads: patch 0 the side, 1 and 2 the caps.
  /// \a capFace numbers the top cap's triangles; 7, beyond the three patches, leaves the part its exact solid.
  void addRod(const std::string& part, double radius, double halfLength, int sides,
              const std::string& boundTo = "", std::uint32_t capFace = 1) const
  {
    const fs::path surfaces = folder / ("surfaces_" + part + ".bin");
    hepcad::test::SceneFolder::writeRodSurfaces(surfaces.string(), radius, halfLength);
    std::vector<std::array<float, 9>> triangles;
    std::vector<std::uint32_t> faces;
    auto corner = [&](int i, double z) {
      const double phi = 2. * M_PI * i / sides;
      return std::array<float, 3>{float(radius * std::cos(phi)), float(radius * std::sin(phi)), float(z)};
    };
    auto add = [&](std::array<float, 3> a, std::array<float, 3> b, std::array<float, 3> c, std::uint32_t face) {
      triangles.push_back({a[0], a[1], a[2], b[0], b[1], b[2], c[0], c[1], c[2]});
      faces.push_back(face);
    };
    const std::array<float, 3> top = {0.f, 0.f, float(halfLength)};
    const std::array<float, 3> bottom = {0.f, 0.f, float(-halfLength)};
    for (int i = 0; i < sides; ++i) {
      add(corner(i, -halfLength), corner(i + 1, -halfLength), corner(i + 1, halfLength), 0);
      add(corner(i, -halfLength), corner(i + 1, halfLength), corner(i, halfLength), 0);
      add(top, corner(i, halfLength), corner(i + 1, halfLength), capFace);
      add(bottom, corner(i + 1, -halfLength), corner(i, -halfLength), 2);
    }
    const std::string digest = boundTo.empty() ? hy::sha256Hex(surfaces.string()) : boundTo;
    std::ofstream out(folder / ("hybridmesh_" + part + ".bin"), std::ios::binary);
    auto u32 = [&](std::uint32_t value) { out.write(reinterpret_cast<const char*>(&value), sizeof(value)); };
    out.write(hy::kConverterMeshMagic, sizeof(hy::kConverterMeshMagic));
    u32(hy::kConverterMeshVersion);
    for (size_t k = 0; k < 32; ++k) {
      const char byte = char(std::stoi(digest.substr(2 * k, 2), nullptr, 16));
      out.write(&byte, 1);
    }
    u32(3);
    const double sag = radius * (1. - std::cos(M_PI / sides));
    for (const double deflection : {sag, 0., 0.}) {
      out.write(reinterpret_cast<const char*>(&deflection), sizeof(deflection));
    }
    u32(std::uint32_t(triangles.size()));
    for (const auto& t : triangles) {
      out.write(reinterpret_cast<const char*>(t.data()), sizeof(float) * t.size());
    }
    for (const auto face : faces) {
      u32(face);
    }
  }

  std::string sidecarDigest(const std::string& part) const
  {
    return hy::sha256Hex((folder / ("hybrid_" + part + ".bin")).string());
  }
};
} // namespace

BOOST_AUTO_TEST_CASE(EachPartGetsASidecarThatLoads)
{
  RodFolder f("loads", 2);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  BOOST_REQUIRE_EQUAL(parts.size(), 2u);
  for (const auto& part : parts) {
    const hp::Result result = hp::preparePart(part, {});
    BOOST_TEST_INFO(part.name << ": " << result.reason);
    BOOST_CHECK(result.status == hp::Result::Written);
    BOOST_CHECK_EQUAL(result.sidecarSha256, f.sidecarDigest(part.name));
    BOOST_CHECK_GT(result.cpuSeconds, 0.);
    hepcad::HEPCadSurfaceSolid solid(part.name.c_str());
    BOOST_REQUIRE(hepcad::LoadSurfaceSolid(part.surfaces.string(), solid));
    solid.CloseShape(false);
    BOOST_CHECK(hy::loadHybridFor(part.surfaces.string(), solid.GetSurfaceData()));
  }
}

BOOST_AUTO_TEST_CASE(TheEnvironmentDoesNotChangeASidecar)
{
  RodFolder f("environment", 1);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  BOOST_REQUIRE_EQUAL(parts.size(), 1u);
  ::unsetenv("HEPCAD_HYBRID_ACCEL");
  ::unsetenv("HEPCAD_SURFACE_ACCEL");
  const std::string plain = hp::preparePart(parts[0], {}).sidecarSha256;
  ::setenv("HEPCAD_HYBRID_ACCEL", "embree", 1);
  ::setenv("HEPCAD_SURFACE_ACCEL", "embree", 1);
  BOOST_CHECK(hy::HybridBuildOptions{}.accel == hepcad::Accel::Bvh2);
  const std::string withEmbree = hp::preparePart(parts[0], {}).sidecarSha256;
  ::unsetenv("HEPCAD_HYBRID_ACCEL");
  ::unsetenv("HEPCAD_SURFACE_ACCEL");
  BOOST_CHECK(!plain.empty());
  BOOST_CHECK_EQUAL(plain, withEmbree);
}

BOOST_AUTO_TEST_CASE(PartsAreChosenByNameOrByMatch)
{
  RodFolder f("names", 3);
  std::vector<std::string> missing;
  auto names = [](const std::vector<hp::Part>& parts) {
    std::vector<std::string> out;
    for (const auto& part : parts) {
      out.push_back(part.name);
    }
    return out;
  };
  BOOST_TEST(names(hp::findParts(f.folder, {"rod2", "rod0"}, "", missing)) == (std::vector<std::string>{"rod0", "rod2"}),
             boost::test_tools::per_element());
  BOOST_CHECK(missing.empty());
  BOOST_TEST(names(hp::findParts(f.folder, {}, "d1", missing)) == std::vector<std::string>{"rod1"},
             boost::test_tools::per_element());
  hp::findParts(f.folder, {"rod1", "rod9"}, "", missing);
  BOOST_TEST(missing == std::vector<std::string>{"rod9"}, boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(AMeshForOtherSurfacesFails)
{
  RodFolder f("stale", 0);
  f.addRod("stale", 1., 2., 24, std::string(64, '0'));
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  BOOST_REQUIRE_EQUAL(parts.size(), 1u);
  const hp::Result result = hp::preparePart(parts[0], {});
  BOOST_CHECK(result.status == hp::Result::Failed);
  BOOST_CHECK(!fs::exists(f.folder / "hybrid_stale.bin"));
}

namespace
{
/// Runs the built tool with \a arguments and returns its exit status.
int runTool(const std::string& arguments)
{
  const int status = std::system((std::string(HEPCAD_PREPARE_TOOL) + " " + arguments + " > /dev/null 2>&1").c_str());
  return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

nlohmann::json readReport(const fs::path& path)
{
  std::ifstream in(path);
  return nlohmann::json::parse(in);
}
} // namespace

BOOST_AUTO_TEST_CASE(TheToolReportsEachPartAndRemovesAStaleSidecar)
{
  RodFolder f("tool", 1);
  f.addRod("kept", 1., 2., 24, "", 7);
  // a sidecar left by an earlier run, which the part no longer gets
  std::ofstream(f.folder / "hybrid_kept.bin") << "an earlier run";
  BOOST_CHECK_EQUAL(runTool(f.folder.string()), 0);
  BOOST_CHECK(fs::exists(f.folder / "hybrid_rod0.bin"));
  BOOST_CHECK(!fs::exists(f.folder / "hybrid_kept.bin"));
  BOOST_CHECK(!fs::exists(f.folder / "hybrid_rod0.bin.partial"));
  const auto report = readReport(f.folder / "hybrid_prepare.json");
  BOOST_CHECK_EQUAL(report["kernel_version"].get<int>(), int(hy::kHybridKernelVersion));
  BOOST_REQUIRE_EQUAL(report["parts"].size(), 2u);
  BOOST_CHECK_EQUAL(report["parts"][0]["part"].get<std::string>(), "kept");
  BOOST_CHECK_EQUAL(report["parts"][0]["status"].get<std::string>(), "exact");
  BOOST_CHECK_EQUAL(report["parts"][1]["status"].get<std::string>(), "written");
  BOOST_CHECK_EQUAL(report["parts"][1]["sidecar_sha256"].get<std::string>(), f.sidecarDigest("rod0"));
}

BOOST_AUTO_TEST_CASE(TheToolTakesPartsByNameOrFromAFile)
{
  RodFolder f("toolnames", 3);
  { std::ofstream(f.folder / "list.txt") << "rod2\n"; }
  const fs::path report = f.folder / "two.json";
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " rod0 --parts " + (f.folder / "list.txt").string() + " --report " +
                            report.string()),
                    0);
  const auto parts = readReport(report)["parts"];
  BOOST_REQUIRE_EQUAL(parts.size(), 2u);
  BOOST_CHECK_EQUAL(parts[0]["part"].get<std::string>(), "rod0");
  BOOST_CHECK_EQUAL(parts[1]["part"].get<std::string>(), "rod2");
  BOOST_CHECK(!fs::exists(f.folder / "hybrid_rod1.bin"));
}

BOOST_AUTO_TEST_CASE(TheToolsExitStatusSaysWhatWentWrong)
{
  RodFolder f("toolexit", 1);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --no-such-option"), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " rod9"), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --threshold nan"), 2);
  BOOST_CHECK_EQUAL(runTool((f.folder / "nothing").string()), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --report " + (f.folder / "none" / "r.json").string()), 1);
  f.addRod("stale", 1., 2., 24, std::string(64, '0'));
  BOOST_CHECK_EQUAL(runTool(f.folder.string()), 1);
}

BOOST_AUTO_TEST_CASE(TheDearestPartsStartFirst)
{
  RodFolder f("order", 3);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  BOOST_TEST(hp::startOrder(parts) == (std::vector<size_t>{2, 1, 0}), boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(ResultsComeInPartOrderWhateverFinishesFirst)
{
  for (const unsigned jobs : {1u, 2u, 5u}) {
    std::vector<size_t> seen;
    // item 0 starts first and finishes last
    hp::runInOrder(
      {0, 1, 2, 3, 4}, jobs,
      [](size_t k) {
        std::this_thread::sleep_for(std::chrono::milliseconds(k == 0 ? 50 : 1));
        return std::to_string(k);
      },
      [&](size_t k, const std::string& value) {
        seen.push_back(k);
        BOOST_CHECK_EQUAL(value, std::to_string(k));
      });
    BOOST_TEST(seen == (std::vector<size_t>{0, 1, 2, 3, 4}), boost::test_tools::per_element());
  }
}

BOOST_AUTO_TEST_CASE(OneThreadTakesTheItemsInTheGivenOrder)
{
  std::vector<size_t> started;
  hp::runInOrder({2, 0, 1}, 1, [&](size_t k) { started.push_back(k); return k; }, [](size_t, size_t) {});
  BOOST_TEST(started == (std::vector<size_t>{2, 0, 1}), boost::test_tools::per_element());
}

BOOST_AUTO_TEST_CASE(TwoThreadsRunTwoItemsAtOnce)
{
  // each item waits, up to 10 s, until the other has started
  std::mutex mutex;
  std::condition_variable cv;
  int started = 0;
  std::vector<bool> together(2, false);
  hp::runInOrder(
    {0, 1}, 2,
    [&](size_t) {
      std::unique_lock<std::mutex> lock(mutex);
      ++started;
      cv.notify_all();
      return cv.wait_for(lock, std::chrono::seconds(10), [&] { return started == 2; });
    },
    [&](size_t k, bool value) { together[k] = value; });
  BOOST_CHECK(together[0] && together[1]);
}

BOOST_AUTO_TEST_CASE(AFailedRunSaysSo)
{
  BOOST_CHECK_THROW(hp::runInOrder({0, 0}, 2, [](size_t k) { return k; }, [](size_t, size_t) {}), std::invalid_argument);
  BOOST_CHECK_THROW(hp::runInOrder({0, 2}, 2, [](size_t k) { return k; }, [](size_t, size_t) {}), std::invalid_argument);
  BOOST_CHECK_THROW(hp::runInOrder(
                      {0, 1, 2, 3}, 2,
                      [](size_t k) {
                        if (k == 2) {
                          throw std::runtime_error("broken item");
                        }
                        return k;
                      },
                      [](size_t, size_t) {}),
                    std::runtime_error);
  BOOST_CHECK_THROW(hp::runInOrder({0, 1, 2}, 3, [](size_t k) { return k; },
                                   [](size_t, size_t) { throw std::runtime_error("broken consumer"); }),
                    std::runtime_error);
}

BOOST_AUTO_TEST_CASE(ThreadsGiveTheSerialSidecarsAndCounts)
{
  RodFolder f("threads", 4);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  std::vector<hp::Result> serial;
  for (const auto& part : parts) {
    serial.push_back(hp::preparePart(part, {}));
  }
  std::vector<hp::Result> threaded(parts.size());
  hp::runInOrder(
    hp::startOrder(parts), 4, [&](size_t k) { return hp::preparePart(parts[k], {}); },
    [&](size_t k, const hp::Result& result) { threaded[k] = result; });
  for (size_t k = 0; k < parts.size(); ++k) {
    BOOST_TEST_INFO(parts[k].name);
    BOOST_CHECK(threaded[k].status == hp::Result::Written);
    BOOST_CHECK_EQUAL(threaded[k].sidecarSha256, serial[k].sidecarSha256);
    // the preference's counters are per thread, so a part must count only its own queries
    BOOST_CHECK_EQUAL(threaded[k].preference.queries, serial[k].preference.queries);
    BOOST_CHECK_EQUAL(threaded[k].preference.exactCandidates, serial[k].preference.exactCandidates);
    BOOST_CHECK_EQUAL(threaded[k].preference.hybridCandidates, serial[k].preference.hybridCandidates);
    BOOST_CHECK_EQUAL(threaded[k].preference.hybridLeaves, serial[k].preference.hybridLeaves);
    BOOST_CHECK_GT(serial[k].preference.hybridLeaves, 0);
  }
}

BOOST_AUTO_TEST_CASE(TheDefaultThreadsAreTheCoresTheProcessMayUse)
{
  cpu_set_t all;
  BOOST_REQUIRE_EQUAL(sched_getaffinity(0, sizeof(all), &all), 0);
  // the test process gets its cores back whatever fails below
  struct Restore {
    cpu_set_t mask;
    ~Restore() { sched_setaffinity(0, sizeof(mask), &mask); }
  } restore{all};
  int first = -1;
  for (int cpu = 0; cpu < CPU_SETSIZE && first < 0; ++cpu) {
    first = CPU_ISSET(cpu, &all) ? cpu : -1;
  }
  cpu_set_t one;
  CPU_ZERO(&one);
  CPU_SET(first, &one);
  BOOST_REQUIRE_EQUAL(sched_setaffinity(0, sizeof(one), &one), 0);
  BOOST_CHECK_EQUAL(hp::usableCores(), 1u);
  BOOST_CHECK_EQUAL(hp::defaultJobs(), 1u);
  BOOST_REQUIRE_EQUAL(sched_setaffinity(0, sizeof(all), &all), 0);
  BOOST_CHECK_EQUAL(hp::usableCores(), unsigned(CPU_COUNT(&all)));
  BOOST_CHECK_EQUAL(hp::defaultJobs(), hp::usableCores());
}

BOOST_AUTO_TEST_CASE(TheToolTakesItsThreadsFromJobs)
{
  RodFolder f("tooljobs", 3);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --jobs 0"), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --jobs x"), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --jobs 2"), 0);
  BOOST_CHECK_EQUAL(readReport(f.folder / "hybrid_prepare.json")["jobs"].get<int>(), 2);
  BOOST_CHECK_EQUAL(runTool(f.folder.string() + " --jobs 9"), 0);
  BOOST_CHECK_EQUAL(readReport(f.folder / "hybrid_prepare.json")["jobs"].get<int>(), 9);
}

BOOST_AUTO_TEST_CASE(BlocksOnOtherThreadsInAnyOrderGiveTheSameHybrid)
{
  RodFolder f("blocks", 1);
  std::vector<std::string> missing;
  const auto part = hp::findParts(f.folder, {}, "", missing).at(0);
  hepcad::HEPCadSurfaceSolid solid("blocks");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(part.surfaces.string(), solid));
  solid.CloseShape(false);
  hy::ConverterMesh mesh;
  BOOST_REQUIRE(hy::readConverterMesh(part.mesh.string(), mesh));
  auto build = [&](const hy::HybridBuildOptions& options) {
    return hy::buildHybridWithPatches(solid.GetSurfaceData(), mesh.vertices, mesh.triangles, mesh.face,
                                      mesh.deflection, options);
  };
  hy::HybridBuildOptions serial;
  // every block on a thread of its own, the last block first
  hy::HybridBuildOptions reversed = serial;
  std::atomic<int> blocksRun{0};
  reversed.forBlocks = [&](size_t n, const std::function<void(size_t)>& body) {
    for (size_t b = n; b-- > 0;) {
      std::thread([&, b] { body(b); }).join();
      ++blocksRun;
    }
  };
  const auto a = build(serial);
  const auto b = build(reversed);
  BOOST_REQUIRE(a && b);
  BOOST_CHECK_GT(blocksRun.load(), 60);
  BOOST_TEST(a->patchEpsilon == b->patchEpsilon, boost::test_tools::per_element());
  BOOST_TEST(a->meshToPatch == b->meshToPatch, boost::test_tools::per_element());
  BOOST_TEST(a->patchToMesh == b->patchToMesh, boost::test_tools::per_element());
  BOOST_TEST(a->patchSamples == b->patchSamples, boost::test_tools::per_element());
  BOOST_CHECK(!b->options.forBlocks);
  const auto pa = hy::measurePreference(*a);
  const auto pb = hy::measurePreference(*b, hy::kHybridPreferenceThreshold, reversed.forBlocks);
  BOOST_CHECK_EQUAL(pa.queries, pb.queries);
  BOOST_CHECK_EQUAL(pa.exactCandidates, pb.exactCandidates);
  BOOST_CHECK_EQUAL(pa.hybridCandidates, pb.hybridCandidates);
  BOOST_CHECK_EQUAL(pa.hybridLeaves, pb.hybridLeaves);
  BOOST_CHECK_GT(pa.queries, 4000);
}

BOOST_AUTO_TEST_CASE(IdleThreadsHelpTheLastPartToTheSameSidecar)
{
  RodFolder f("helped", 1);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  const hp::Result alone = hp::preparePart(parts[0], {});
  hp::BlockHelpers helpers;
  hp::Settings settings;
  settings.helpers = &helpers;
  helpers.expect(1);
  hp::Result helped;
  hp::runInOrder(
    {0}, 4,
    [&](size_t) {
      hp::Result result = hp::preparePart(parts[0], settings);
      helpers.partDone();
      return result;
    },
    [&](size_t, const hp::Result& result) { helped = result; },
    [&](const std::atomic<bool>& stop) { helpers.help(stop); });
  BOOST_CHECK(helped.status == hp::Result::Written);
  BOOST_CHECK_EQUAL(helped.sidecarSha256, alone.sidecarSha256);
  BOOST_CHECK_EQUAL(helped.preference.hybridLeaves, alone.preference.hybridLeaves);
}

namespace
{
/// Idle threads that help \a helpers until they are told to stop.
struct IdleThreads {
  std::atomic<bool> stop{false};
  std::vector<std::jthread> threads;
  IdleThreads(hp::BlockHelpers& helpers, int count)
  {
    for (int t = 0; t < count; ++t) {
      threads.emplace_back([&] { helpers.help(stop); });
    }
  }
  ~IdleThreads()
  {
    stop = true;
    threads.clear();
  }
};
} // namespace

BOOST_AUTO_TEST_CASE(HelpersRunEachBlockOnceAndPassExceptionsOn)
{
  hp::BlockHelpers helpers;
  helpers.expect(1);
  std::vector<std::atomic<int>> runs(500);
  {
    IdleThreads idle(helpers, 3);
    helpers.run(runs.size(), [&](size_t b) { ++runs[b]; });
    BOOST_CHECK_THROW(helpers.run(10,
                                  [](size_t b) {
                                    if (b == 7) {
                                      throw std::runtime_error("broken block");
                                    }
                                  }),
                      std::runtime_error);
    helpers.partDone();
  }
  for (const auto& count : runs) {
    BOOST_CHECK_EQUAL(count.load(), 1);
  }
}

BOOST_AUTO_TEST_CASE(AnIdleThreadTakesABlockAndRunWaitsForIt)
{
  hp::BlockHelpers helpers;
  helpers.expect(1);
  IdleThreads idle(helpers, 1);
  // each of the two blocks waits up to 10 s until the other has started, then works a little longer
  std::mutex mutex;
  std::condition_variable cv;
  int started = 0;
  std::array<std::thread::id, 2> ran;
  std::atomic<int> finished{0};
  const std::thread::id caller = std::this_thread::get_id();
  helpers.run(2, [&](size_t b) {
    {
      std::unique_lock<std::mutex> lock(mutex);
      ran[b] = std::this_thread::get_id();
      ++started;
      cv.notify_all();
      cv.wait_for(lock, std::chrono::seconds(10), [&] { return started == 2; });
    }
    if (std::this_thread::get_id() != caller) {
      std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    ++finished;
  });
  BOOST_CHECK(ran[0] != ran[1]);
  BOOST_CHECK_EQUAL(finished.load(), 2);
  helpers.partDone();
}

BOOST_AUTO_TEST_CASE(AHelperWaitsForBlocksThatComeLater)
{
  hp::BlockHelpers helpers;
  helpers.expect(1);
  IdleThreads idle(helpers, 1);
  // the helper finds nothing to take at first, and must still be there when the blocks come
  std::this_thread::sleep_for(std::chrono::milliseconds(50));
  std::mutex mutex;
  std::condition_variable cv;
  int started = 0;
  std::array<std::thread::id, 2> ran;
  helpers.run(2, [&](size_t b) {
    std::unique_lock<std::mutex> lock(mutex);
    ran[b] = std::this_thread::get_id();
    ++started;
    cv.notify_all();
    cv.wait_for(lock, std::chrono::seconds(10), [&] { return started == 2; });
  });
  BOOST_CHECK(ran[0] != ran[1]);
  helpers.partDone();
}

BOOST_AUTO_TEST_CASE(AStoppedRunReleasesItsHelpers)
{
  // more items than threads, and the consumer throws on the first: the helpers must leave though 7 items never end
  hp::BlockHelpers helpers;
  helpers.expect(8);
  BOOST_CHECK_THROW(hp::runInOrder(
                      {0, 1, 2, 3, 4, 5, 6, 7}, 2,
                      [&](size_t k) {
                        std::this_thread::sleep_for(std::chrono::milliseconds(20));
                        return k;
                      },
                      [](size_t, size_t) { throw std::runtime_error("broken consumer"); },
                      [&](const std::atomic<bool>& stop) { helpers.help(stop); }),
                    std::runtime_error);
}

BOOST_AUTO_TEST_CASE(EveryBlockHasItsOwnSeed)
{
  std::set<uint64_t> seeds;
  for (unsigned seed : {1u, 2u, 0x05000001u}) {
    for (uint64_t phase = 1; phase <= 4; ++phase) {
      for (uint64_t block = 0; block < 500; ++block) {
        seeds.insert(hy::detail::blockSeed(seed, phase, block));
      }
    }
  }
  BOOST_CHECK_EQUAL(seeds.size(), 3u * 4u * 500u);
}

BOOST_AUTO_TEST_CASE(APartIsSeededFromItsSurfacesNotItsName)
{
  RodFolder f("seed", 0);
  f.addRod("first", 1.5, 2.5, 32);
  f.addRod("second", 1.5, 2.5, 32);
  std::vector<std::string> missing;
  const auto parts = hp::findParts(f.folder, {}, "", missing);
  const hp::Result a = hp::preparePart(parts[0], {}), b = hp::preparePart(parts[1], {});
  BOOST_CHECK_EQUAL(a.sidecarSha256, b.sidecarSha256);
  // the default seed draws other samples
  hepcad::HEPCadSurfaceSolid solid("seed");
  BOOST_REQUIRE(hepcad::LoadSurfaceSolid(parts[0].surfaces.string(), solid));
  solid.CloseShape(false);
  hy::ConverterMesh mesh;
  BOOST_REQUIRE(hy::readConverterMesh(parts[0].mesh.string(), mesh));
  const auto h = hy::buildHybridWithPatches(solid.GetSurfaceData(), mesh.vertices, mesh.triangles, mesh.face,
                                            mesh.deflection);
  BOOST_REQUIRE(h);
  BOOST_CHECK_NE(hy::measurePreference(*h).hybridLeaves, a.preference.hybridLeaves);
}
