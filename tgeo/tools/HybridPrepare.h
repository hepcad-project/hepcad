// Copyright (C) CERN
// SPDX-License-Identifier: Apache-2.0

// The hybrid preparation of a converted folder: hybridmesh_<part>.bin and surfaces_<part>.bin to hybrid_<part>.bin.
#ifndef HEPCAD_TOOLS_HYBRIDPREPARE_H
#define HEPCAD_TOOLS_HYBRIDPREPARE_H

#include "hepcad/tgeo/HEPCadSurfaceSolid.h"
#include "hepcad/tgeo/SurfaceSolidIO.h"
#include "hepcad/hybrid/HybridSidecar.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <exception>
#include <filesystem>
#include <functional>
#include <list>
#include <mutex>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

#include <sched.h>

namespace hepcad::prepare
{
namespace fs = std::filesystem;
namespace hs = hepcad::surface;
namespace hy = hepcad::hybrid;

/// One part of a folder: its name and its two input files.
struct Part {
  std::string name;
  fs::path mesh;
  fs::path surfaces;
};

/// The parts of \a folder in name order: those named in \a names, else every part with a hybridmesh_<part>.bin whose
/// name contains \a match. A name without its mesh file is reported in \a missing.
inline std::vector<Part> findParts(const fs::path& folder, const std::vector<std::string>& names,
                                   const std::string& match, std::vector<std::string>& missing)
{
  std::set<std::string> chosen;
  if (names.empty()) {
    for (const auto& entry : fs::directory_iterator(folder)) {
      const std::string file = entry.path().filename().string();
      if (file.rfind("hybridmesh_", 0) == 0 && entry.path().extension() == ".bin") {
        const std::string name = entry.path().stem().string().substr(std::string("hybridmesh_").size());
        if (name.find(match) != std::string::npos) {
          chosen.insert(name);
        }
      }
    }
  } else {
    for (const auto& name : names) {
      if (fs::exists(folder / ("hybridmesh_" + name + ".bin"))) {
        chosen.insert(name);
      } else {
        missing.push_back(name);
      }
    }
  }
  std::vector<Part> parts;
  for (const auto& name : chosen) {
    parts.push_back({name, folder / ("hybridmesh_" + name + ".bin"), folder / ("surfaces_" + name + ".bin")});
  }
  return parts;
}

namespace detail
{
inline double threadCpuSeconds()
{
  timespec now{};
  clock_gettime(CLOCK_THREAD_CPUTIME_ID, &now);
  return double(now.tv_sec) + 1.e-9 * double(now.tv_nsec);
}
} // namespace detail

/// Lets the threads that have run out of parts take blocks of the parts still running.
class BlockHelpers
{
 public:
  /// Runs body(b) for every b in [0, n), here and on idle threads; returns the CPU seconds the others spent on it.
  double run(size_t n, const std::function<void(size_t)>& body)
  {
    Batch batch{n, &body};
    {
      std::lock_guard<std::mutex> lock(mMutex);
      mOpen.push_back(&batch);
    }
    mChanged.notify_all();
    for (size_t b = batch.next++; b < n; b = batch.next++) {
      execute(batch, b);
      std::lock_guard<std::mutex> lock(mMutex);
      ++batch.finished;
    }
    std::unique_lock<std::mutex> lock(mMutex);
    mOpen.remove(&batch);
    mChanged.wait(lock, [&] { return batch.finished == n; });
    if (batch.thrown) {
      std::rethrow_exception(batch.thrown);
    }
    return batch.helperCpu;
  }

  /// Sets how many parts will run; help() returns once they are all done.
  void expect(size_t parts)
  {
    std::lock_guard<std::mutex> lock(mMutex);
    mPending = parts;
  }

  /// Marks one part as done, whether it ran or was dropped.
  void partDone()
  {
    {
      std::lock_guard<std::mutex> lock(mMutex);
      mPending -= mPending > 0 ? 1 : 0;
    }
    mChanged.notify_all();
  }

  /// Takes blocks of the parts still running until all are done or \a stop is set; for a thread with no part left.
  void help(const std::atomic<bool>& stop)
  {
    std::unique_lock<std::mutex> lock(mMutex);
    while (true) {
      Batch* batch = nullptr;
      size_t b = 0;
      for (Batch* open : mOpen) {
        b = open->next++;
        if (b < open->n) {
          batch = open;
          break;
        }
      }
      if (batch != nullptr) {
        lock.unlock();
        const double start = detail::threadCpuSeconds();
        execute(*batch, b);
        const double spent = detail::threadCpuSeconds() - start;
        lock.lock();
        batch->helperCpu += spent;
        ++batch->finished;
        mChanged.notify_all();
        continue;
      }
      if (mPending == 0 || stop) {
        return;
      }
      // a stop sets no notification, so look again now and then
      mChanged.wait_for(lock, std::chrono::milliseconds(100));
    }
  }

 private:
  struct Batch {
    size_t n;
    const std::function<void(size_t)>* body;
    std::atomic<size_t> next{0};
    size_t finished = 0; ///< blocks done, under the mutex
    double helperCpu = 0.;
    std::exception_ptr thrown;
  };

  void execute(Batch& batch, size_t b)
  {
    try {
      (*batch.body)(b);
    } catch (...) {
      std::lock_guard<std::mutex> lock(mMutex);
      batch.thrown = batch.thrown ? batch.thrown : std::current_exception();
    }
  }

  std::mutex mMutex;
  std::condition_variable mChanged;
  std::list<Batch*> mOpen;
  size_t mPending = 0;
};

/// How every part is prepared.
struct Settings {
  double threshold = hy::kHybridPreferenceThreshold;
  bool compareRecovered = false;
  BlockHelpers* helpers = nullptr; ///< null: each part's blocks run on its own thread
};

/// What the preparation of one part gave.
struct Result {
  enum Status { Written, KeptExact, Failed };
  Status status = Failed;
  std::string reason;  ///< why the exact solid stays, or what failed
  std::string row;     ///< the line of the table on stdout
  double buildSeconds = 0.;
  double cpuSeconds = 0.; ///< CPU time for the whole part, load and other threads' blocks included
  std::string sidecarSha256;
  size_t patches = 0;
  size_t triangles = 0;
  hy::HybridPreference preference;
};

/// The header of the table that Result::row continues.
inline std::string tableHeader(double threshold)
{
  // cross: crossing triangle pairs found, left after repair, and the repair rounds; tris: after repair
  // ff: free-form faces; pieces, dropped: their certified and beyond-the-face pieces; cbox: uncertified pieces
  // queries, candEx, candHy, leavesHy: the preference's queries and per query the exact candidates, hybrid patches
  // and hybrid slab leaves; pref: what solid="auto" takes
  char line[512];
  std::snprintf(line, sizeof(line),
                "# preference threshold %.17g exact candidates per query\n"
                "%-32s %6s %7s %5s %5s %5s %5s %6s %5s %3s %9s %9s %9s %9s %6s %7s %8s %4s %8s %8s %5s %7s %7s %7s "
                "%8s %6s\n",
                threshold, "part", "patch", "tris", "degen", "susp", "widen", "fallb", "cross", "left", "rnd",
                "defl_max", "smpl_max", "eps_max", "eps_med", "bydefl", "prep_s", "recov_ok", "ff", "pieces",
                "dropped", "cbox", "queries", "candEx", "candHy", "leavesHy", "pref");
  return line;
}

namespace detail
{
/// TGeoShape's constructor and destructor edit gGeoManager's list of shapes, so they take turns.
inline std::mutex& shapeListMutex()
{
  static std::mutex mutex;
  return mutex;
}

/// A TGeo surface solid made and destroyed under the shape-list lock.
struct LockedShape {
  std::unique_ptr<hepcad::HEPCadSurfaceSolid> solid;
  explicit LockedShape(const std::string& name)
  {
    std::lock_guard<std::mutex> lock(shapeListMutex());
    solid = std::make_unique<hepcad::HEPCadSurfaceSolid>(name.c_str());
  }
  ~LockedShape()
  {
    std::lock_guard<std::mutex> lock(shapeListMutex());
    solid.reset();
  }
  LockedShape(const LockedShape&) = delete;
  LockedShape& operator=(const LockedShape&) = delete;
};

/// The exact data of \a surfaces on bvh v2, or null.
inline std::shared_ptr<const hs::SurfaceData> loadExact(const Part& part)
{
  LockedShape shape(part.name);
  if (!hepcad::LoadSurfaceSolid(part.surfaces.string(), *shape.solid)) {
    return nullptr;
  }
  shape.solid->SetAccel("bvh2");
  shape.solid->CloseShape(false);
  return shape.solid->GetSurfaceData();
}

/// Writes the sidecar under a temporary name and renames it, so that no reader sees half a file.
inline bool writeSidecar(const fs::path& out, const hy::HybridData& h, const std::string& digest,
                         const hy::HybridPreference& preference)
{
  const fs::path partial = fs::path(out.string() + ".partial");
  std::error_code error;
  if (!hy::writeHybridSidecar(partial.string(), h, digest, &preference)) {
    fs::remove(partial, error);
    return false;
  }
  fs::rename(partial, out, error);
  return !error;
}

/// A failed or kept-exact result of \a part, without the sidecar or partial file an earlier run left.
inline Result failure(const Part& part, Result::Status status, const std::string& why, double cpuStart)
{
  Result result;
  result.status = status;
  result.reason = why;
  const fs::path out = part.mesh.parent_path() / ("hybrid_" + part.name + ".bin");
  std::error_code error;
  fs::remove(fs::path(out.string() + ".partial"), error);
  if (fs::remove(out, error)) {
    result.reason += "; the sidecar of an earlier run is removed";
  }
  const char* prefix = status == Result::KeptExact ? "no hybrid, the exact solid stays: " : "";
  char line[1024];
  std::snprintf(line, sizeof(line), "%-32s %s%s", part.name.c_str(), prefix, result.reason.c_str());
  result.row = line;
  result.cpuSeconds = threadCpuSeconds() - cpuStart;
  return result;
}

/// preparePart() without its exception handling.
inline Result prepareUnguarded(const Part& part, const Settings& settings, double cpuStart, double& helperCpu)
{
  const fs::path out = part.mesh.parent_path() / ("hybrid_" + part.name + ".bin");
  Result result;
  auto fail = [&](Result::Status status, const std::string& why) {
    Result failed = failure(part, status, why, cpuStart);
    failed.cpuSeconds += helperCpu;
    return failed;
  };
  hy::ConverterMesh mesh;
  const auto exact = detail::loadExact(part);
  if (!exact || !hy::readConverterMesh(part.mesh.string(), mesh)) {
    return fail(Result::Failed, "cannot be read");
  }
  const std::string digest = hy::sha256Hex(part.surfaces.string());
  if (mesh.surfacesSha256 != digest) {
    return fail(Result::Failed, "per-face mesh was made for other surfaces");
  }
  const auto start = std::chrono::steady_clock::now();
  hy::HybridBuildOptions options;
  options.accel = hepcad::Accel::Bvh2;
  // the part's random streams follow its surfaces, not its name or its place in the folder
  options.seed = unsigned(std::stoul(digest.substr(0, 8), nullptr, 16));
  if (settings.helpers != nullptr) {
    options.forBlocks = [&](size_t n, const std::function<void(size_t)>& body) {
      helperCpu += settings.helpers->run(n, body);
    };
  }
  std::string reason;
  const auto h =
    hy::buildHybridWithPatches(exact, mesh.vertices, mesh.triangles, mesh.face, mesh.deflection, options, {}, &reason);
  result.buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  if (!h) {
    return fail(Result::KeptExact, reason);
  }
  std::vector<double> epsilons;
  double deflectionMax = 0.;
  double sampledMax = 0.;
  long byDeflection = 0;
  for (size_t p = 0; p < exact->surfaces.size(); ++p) {
    epsilons.push_back(h->patchEpsilon[p]);
    deflectionMax = std::max(deflectionMax, h->patchDeflection[p]);
    const double sampled = std::max(h->meshToPatch[p], h->patchToMesh[p]);
    sampledMax = std::max(sampledMax, sampled);
    byDeflection += h->patchDeflection[p] >= h->options.safetyFactor * sampled;
  }
  std::nth_element(epsilons.begin(), epsilons.begin() + epsilons.size() / 2, epsilons.end());
  // the share of triangles whose nearest-patch recovery agrees with the converter's id
  double recovered = -1.;
  if (settings.compareRecovered) {
    // on the converter's triangles as they are, before any crossing repair renumbers them
    hy::testing::Hooks asGiven;
    asGiven.checkCrossings = false;
    hy::HybridBuildOptions fixed = options;
    fixed.fixedEpsilon = 0.;
    const auto byNearest = hy::buildHybrid(exact, mesh.vertices, mesh.triangles, fixed, asGiven);
    long agree = 0;
    for (size_t t = 0; t < mesh.triangles.size(); ++t) {
      agree += byNearest->trianglePatch[t] == mesh.face[t];
    }
    recovered = mesh.triangles.empty() ? 1. : double(agree) / double(mesh.triangles.size());
  }
  result.preference = hy::measurePreference(*h, settings.threshold, options.forBlocks);
  const bool written = writeSidecar(out, *h, digest, result.preference);
  result.status = written ? Result::Written : Result::Failed;
  result.reason = written ? "" : "cannot write " + out.string();
  result.sidecarSha256 = written ? hy::sha256Hex(out.string()) : "";
  result.patches = exact->surfaces.size();
  result.triangles = h->triangles.size();
  const hy::HybridPreference& preference = result.preference;
  char line[1024];
  std::snprintf(line, sizeof(line),
                "%-32s %6zu %7zu %5ld %5ld %5ld %5ld %6ld %5ld %3d %9.2e %9.2e %9.2e %9.2e %6ld %7.1f %8.4f %4ld %8ld "
                "%8ld %5zu %7lld %7.3f %7.3f %8.2f %6s%s",
                part.name.c_str(), exact->surfaces.size(), h->triangles.size(), mesh.degenerate, h->suspectPatches,
                h->widenedPatches, h->fallbackPatches, h->crossingsFound, h->crossingsLeft, h->repairRoundsUsed,
                deflectionMax, sampledMax, h->maxEpsilon, epsilons[epsilons.size() / 2], byDeflection,
                result.buildSeconds, recovered, h->freeFormPatches, h->freeFormPieces, h->freeFormDropped,
                h->cellBoxes.size(), preference.queries, preference.exactPerQuery(), preference.hybridPerQuery(),
                preference.leavesPerQuery(), preference.preferExact ? "exact" : "hybrid",
                written ? "" : "  NOT WRITTEN");
  result.row = line;
  result.cpuSeconds = threadCpuSeconds() - cpuStart + helperCpu;
  return result;
}
} // namespace detail

/// Prepare one part and write its sidecar. The hybrid is built and measured on bvh v2, whatever the environment says.
/// A part that gets no sidecar, also when its preparation throws, loses the one an earlier run left.
inline Result preparePart(const Part& part, const Settings& settings)
{
  const double cpuStart = detail::threadCpuSeconds();
  double helperCpu = 0.;
  auto failed = [&](const std::string& why) {
    Result result = detail::failure(part, Result::Failed, why, cpuStart);
    result.cpuSeconds += helperCpu;
    return result;
  };
  try {
    return detail::prepareUnguarded(part, settings, cpuStart, helperCpu);
  } catch (const std::exception& error) {
    return failed(error.what());
  } catch (...) {
    return failed("an unknown exception");
  }
}

/// The cores this process may run on: its affinity mask, which taskset and cpusets narrow (a CPU quota does not).
inline unsigned usableCores()
{
  cpu_set_t set;
  CPU_ZERO(&set);
  if (sched_getaffinity(0, sizeof(set), &set) == 0) {
    return unsigned(std::max(1, CPU_COUNT(&set)));
  }
  return std::max(1u, std::thread::hardware_concurrency());
}

/// The default number of threads: the usable cores, since threads without a part help the parts still running.
inline unsigned defaultJobs() { return usableCores(); }

/// The expected cost of a part: the size of its two input files.
inline std::uintmax_t expectedCost(const Part& part)
{
  std::error_code error;
  const std::uintmax_t mesh = fs::file_size(part.mesh, error);
  const std::uintmax_t surfaces = fs::file_size(part.surfaces, error);
  return (mesh == std::uintmax_t(-1) ? 0 : mesh) + (surfaces == std::uintmax_t(-1) ? 0 : surfaces);
}

/// The order in which the parts start: the dearest first, equal costs in part order.
inline std::vector<size_t> startOrder(const std::vector<Part>& parts)
{
  std::vector<std::uintmax_t> cost;
  for (const auto& part : parts) {
    cost.push_back(expectedCost(part));
  }
  std::vector<size_t> order(parts.size());
  for (size_t k = 0; k < order.size(); ++k) {
    order[k] = k;
  }
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return cost[a] > cost[b]; });
  return order;
}

/// Runs \a work(k) for each k of \a order, a permutation of 0..n-1, on \a jobs threads, and hands done(k, result) the
/// results on the calling thread in increasing k; a thread with no item left calls idle(stop). An exception of \a work
/// or \a done stops the run and is rethrown.
template <class Work, class Done, class Idle = void (*)(const std::atomic<bool>&)>
void runInOrder(const std::vector<size_t>& order, unsigned jobs, Work work, Done done,
                Idle idle = [](const std::atomic<bool>&) {})
{
  using Value = std::invoke_result_t<Work&, size_t>;
  const size_t count = order.size();
  std::vector<char> seen(count, 0);
  for (const size_t k : order) {
    if (k >= count || seen[k]) {
      throw std::invalid_argument("runInOrder: the order is not a permutation");
    }
    seen[k] = 1;
  }
  std::vector<std::optional<Value>> results(count);
  std::mutex mutex;
  std::condition_variable ready;
  std::atomic<size_t> next{0};
  std::atomic<bool> stop{false};
  std::exception_ptr thrown;
  auto worker = [&] {
    for (size_t k = next++; k < count && !stop; k = next++) {
      try {
        Value value = work(order[k]);
        std::lock_guard<std::mutex> lock(mutex);
        results[order[k]].emplace(std::move(value));
      } catch (...) {
        std::lock_guard<std::mutex> lock(mutex);
        thrown = thrown ? thrown : std::current_exception();
        stop = true;
      }
      ready.notify_all();
    }
    idle(stop);
  };
  std::vector<std::jthread> threads; // joined on the way out, also when done throws
  try {
    for (unsigned t = 0; t < std::max(1u, jobs); ++t) {
      threads.emplace_back(worker);
    }
    for (size_t k = 0; k < count; ++k) {
      std::optional<Value> value;
      {
        std::unique_lock<std::mutex> lock(mutex);
        ready.wait(lock, [&] { return results[k].has_value() || thrown; });
        if (thrown) {
          break;
        }
        value.swap(results[k]);
      }
      done(k, *value);
    }
  } catch (...) {
    stop = true;
    throw;
  }
  threads.clear();
  if (thrown) {
    std::rethrow_exception(thrown);
  }
}

} // namespace hepcad::prepare

#endif
