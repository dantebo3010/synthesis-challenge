"""Verify in parallel processes, each with a single-threaded BLAS.

numpy's BLAS starts one thread per CPU in every process, so N workers on N CPUs
would run N*N threads. The thread count is read when numpy is loaded, so the
workers are spawned, not forked, with the limit already in their environment.
"""

from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os

ONE_THREAD = dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"), "1")


def map_in_processes(fn, items, jobs):
    """Yield fn(item) in the order of `items`. If the caller stops early or is interrupted, the workers are killed."""
    before = {k: os.environ.get(k) for k in ONE_THREAD}
    others = set(multiprocessing.active_children())
    pool = ProcessPoolExecutor(max_workers=min(jobs, len(items)), mp_context=multiprocessing.get_context("spawn"))
    try:
        os.environ.update(ONE_THREAD)
        try:
            results = pool.map(fn, items)  # submits everything, which starts every worker
        finally:
            for k, v in before.items():
                if v is None:
                    del os.environ[k]
                else:
                    os.environ[k] = v
        yield from results
    except BaseException:
        for p in set(multiprocessing.active_children()) - others:
            p.terminate()
        raise
    finally:
        pool.shutdown(cancel_futures=True)
