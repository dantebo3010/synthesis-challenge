"""Verify in parallel processes, each with a single-threaded BLAS.

numpy's BLAS starts one thread per CPU in every process, so N workers on N CPUs
would run N*N threads. The thread count is read when numpy is loaded, so the
workers are spawned, not forked, with the limit already in their environment.
"""

from concurrent.futures import ProcessPoolExecutor, wait
import multiprocessing
import os

ONE_THREAD = dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"), "1")

POLL_SECONDS = 0.1


def map_in_processes(fn, items, jobs, check=None):
    """Yield fn(item) in the order of `items`. If the caller stops early or is interrupted, the workers are killed.

    `check` is called about every POLL_SECONDS while waiting; what it raises stops the work. A signal handler that
    must stop the work should set a flag for `check`, not raise: an exception raised at an arbitrary point in the
    pool's own code can leave one of its locks held, so that shutdown never returns, or be discarded because it
    landed in a weakref callback, so that the work goes on.
    """
    before = {k: os.environ.get(k) for k in ONE_THREAD}
    others = set(multiprocessing.active_children())
    pool = ProcessPoolExecutor(max_workers=min(jobs, len(items)), mp_context=multiprocessing.get_context("spawn"))
    try:
        os.environ.update(ONE_THREAD)
        try:
            futures = [pool.submit(fn, item) for item in items]  # starts every worker
        finally:
            for k, v in before.items():
                if v is None:
                    del os.environ[k]
                else:
                    os.environ[k] = v
        for future in futures:
            while check is not None:
                check()
                if wait([future], timeout=POLL_SECONDS).done:
                    break
            yield future.result()
    except BaseException:
        for p in set(multiprocessing.active_children()) - others:
            p.kill()  # not terminate(): a worker started while SIGTERM is ignored ignores it too
        raise
    finally:
        pool.shutdown(cancel_futures=True)
