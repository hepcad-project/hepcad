# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The converter's worker processes: how many there are, and how each one starts."""

import os

_LIMITS = None  # numpy's BLAS thread limit in this process, kept for its lifetime


def available_cores() -> int:
    """The cores this process may run on: its affinity, which follows taskset and cgroup limits."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # no affinity on this platform
        return os.cpu_count() or 1


def worker_count(jobs, items: int) -> int:
    """Worker processes for `items` work items: `jobs` if given, else the available cores; never more than the
    items, never fewer than one."""
    return max(1, min(jobs if jobs else available_cores(), items))


def limit_blas_threads() -> None:
    """Run numpy's BLAS in one thread in this process and in the workers it forks, which inherit the setting, so that
    no result depends on the number of BLAS threads; the workers already share the cores. It is set here once, never
    in a worker: threadpoolctl inspects every loaded library, which can abort in a child forked from a process that
    ran other threads."""
    global _LIMITS
    if _LIMITS is not None:
        return
    try:
        import numpy  # noqa: F401 -- loads the BLAS to be limited
        from threadpoolctl import threadpool_limits
    except ImportError:
        return
    _LIMITS = threadpool_limits(limits=1, user_api="blas")


def run_unordered(function, items, jobs: int, on_result) -> None:
    """Call `function` on every item in `jobs` forked worker processes, which inherit this process's state, and pass
    each result to `on_result(done, result)` as it comes in. A worker that dies (a crash, or killed for memory) raises
    BrokenProcessPool here instead of leaving the caller waiting; any other error in a worker is raised here as well,
    and the items not yet started are dropped."""
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor, as_completed

    limit_blas_threads()
    pool = ProcessPoolExecutor(max_workers=jobs, mp_context=multiprocessing.get_context("fork"))
    futures = []
    try:
        for item in items:
            futures.append(pool.submit(function, item))
        for done, future in enumerate(as_completed(futures), start=1):
            on_result(done, future.result())
    except BaseException:
        # cancel here: the executor's own cancel_futures is lost once the pool object goes out of scope
        for future in futures:
            future.cancel()
        pool.shutdown(wait=False)
        raise
    pool.shutdown()
