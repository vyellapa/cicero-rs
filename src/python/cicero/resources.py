"""Stage-wide CPU/cache limits and bounded, cost-aware work submission."""
from concurrent.futures import FIRST_COMPLETED, wait
from dataclasses import dataclass
import os
from pathlib import Path


@dataclass(frozen=True)
class ResourceBudget:
    threads: int
    cache_bytes: int = 512 * 1024 * 1024
    queue_multiplier: int = 2

    def __post_init__(self):
        if self.threads < 1 or self.cache_bytes < 0 or self.queue_multiplier < 1:
            raise ValueError('Threads/queue multiplier must be positive and cache bytes nonnegative')

    def workers(self, reserved=0):
        if reserved < 0 or reserved >= self.threads:
            if reserved == 0:
                return self.threads
            raise ValueError('Reservations must leave at least one compute slot')
        return self.threads - reserved

    def cache_per_worker(self, reserved=0):
        return self.cache_bytes // self.workers(reserved)

    def pending_limit(self, reserved=0):
        return self.workers(reserved) * self.queue_multiplier

    def child_environment(self):
        env = dict(os.environ)
        # Each scheduled job owns one CPU slot. External tools and numerical
        # libraries must not create another unbounded thread pool within it.
        for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                    'RAYON_NUM_THREADS', 'POLARS_MAX_THREADS'):
            env[key] = '1'
        return env


def bounded_completed(executor, function, tasks, maximum_pending):
    """Yield completed (Future, task) pairs without submitting the whole sample.

    Callers sort tasks by decreasing estimated cost before submitting, and merge
    results by original encounter index before any global selection or ranking.
    """
    if maximum_pending < 1:
        raise ValueError('Pending queue limit must be positive')
    iterator = iter(tasks)
    pending = {}
    exhausted = False
    try:
        while pending or not exhausted:
            while len(pending) < maximum_pending and not exhausted:
                try:
                    task = next(iterator)
                except StopIteration:
                    exhausted = True
                else:
                    pending[executor.submit(function, task)] = task
            if not pending:
                break
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                task = pending.pop(future)
                yield future, task
    finally:
        for future in pending:
            future.cancel()


def available_threads():
    limits = [os.cpu_count() or 1]
    if hasattr(os, 'sched_getaffinity'):
        try:
            limits.append(len(os.sched_getaffinity(0)))
        except OSError:
            pass
    try:
        quota, period = Path('/sys/fs/cgroup/cpu.max').read_text().split()
        if quota != 'max':
            limits.append((int(quota) + int(period) - 1) // int(period))
    except (OSError, ValueError):
        try:
            quota = int(Path('/sys/fs/cgroup/cpu/cpu.cfs_quota_us').read_text())
            period = int(Path('/sys/fs/cgroup/cpu/cpu.cfs_period_us').read_text())
            if quota > 0:
                limits.append((quota + period - 1) // period)
        except (OSError, ValueError):
            pass
    return max(1, min(limits))


def cgroup_cpu_stats():
    """Aggregate container CPU counters, including an already-running gfServer."""
    try:
        return {key: int(value) for key, value in
                (line.split() for line in Path('/sys/fs/cgroup/cpu.stat').read_text().splitlines())}
    except (OSError, ValueError):
        return {}
