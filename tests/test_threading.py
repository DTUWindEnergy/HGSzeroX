# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Concurrent use from several threads.

The solver releases the GIL, so solves already overlap on regular CPython; on
free-threaded CPython the Python-side code runs in parallel as well.
"""

import sys
import sysconfig
import time
from concurrent.futures import ThreadPoolExecutor

import pytest

import hgszerox

from . import instances

SEEDS = range(1, 9)
PROBLEM = instances.load('cazzaro_2022')


def solve(seed, **kwargs):
    # n_iter_no_improvement with max_restarts=0 and time_limit=0 keeps each run
    # deterministic.
    lines = []
    solution = hgszerox.solve(
        **PROBLEM,
        capacity=6,
        seed=seed,
        n_iter_no_improvement=300,
        max_restarts=0,
        verbose=True,
        log_callback=lines.append,
        **kwargs,
    )
    return solution, ''.join(lines)


def test_gil_stays_disabled():
    if not sysconfig.get_config_var('Py_GIL_DISABLED'):
        pytest.skip('not a free-threaded build')
    # Importing an extension not marked free-threading safe re-enables the GIL.
    assert not sys._is_gil_enabled()


def test_concurrent_solves_match_sequential():
    sequential = [solve(seed) for seed in SEEDS]
    with ThreadPoolExecutor(max_workers=4) as pool:
        concurrent = list(pool.map(solve, SEEDS))

    for (seq, _), (conc, conc_lines) in zip(sequential, concurrent, strict=True):
        assert conc.length == seq.length
        assert conc.groups == seq.groups
        # Each callback received exactly its own run's log, from its own thread.
        assert conc_lines == conc.log != ''


@pytest.mark.parametrize('threads', [2, 4])
def test_worker_threads_produce_valid_solution(threads):
    sol, _ = solve(1, n_threads=threads)
    assert sol.feasible
    assert sol.n_crossings == 0


def test_concurrent_pool_reads():
    solution, _ = solve(1)
    pool = solution.pool
    n = len(pool)
    assert n > 0

    def read_all(_):
        return [pool[i] for i in range(n)], [pool[i].groups for i in range(n)]

    with ThreadPoolExecutor(max_workers=8) as executor:
        reads = list(executor.map(read_all, range(8)))

    entries, groups = reads[0]
    for other_entries, other_groups in reads[1:]:
        # The lazy cache hands every thread the same entry objects.
        assert all(a is b for a, b in zip(entries, other_entries, strict=True))
        assert other_groups == groups


def test_n_threads_must_be_positive():
    with pytest.raises(ValueError):
        hgszerox.solve(
            **PROBLEM,
            capacity=6,
            n_iter_no_improvement=10,
            max_restarts=0,
            n_threads=0,
        )


@pytest.mark.parametrize('threads', [2, 4])
def test_worker_threads_with_max_iter_and_restarts(threads):
    sol = hgszerox.solve(
        **PROBLEM,
        capacity=6,
        seed=1,
        n_iter_no_improvement=150,
        max_iter=500,
        time_limit=0.0,
        n_threads=threads,
    )
    assert sol.feasible
    assert sol.termination == 'iteration_limit'


@pytest.mark.parametrize('threads', [1, 2])
def test_time_limit_bounds_active_solve_time(threads):
    start = time.monotonic()
    sol = hgszerox.solve(
        **PROBLEM,
        capacity=6,
        seed=1,
        n_iter_no_improvement=10**9,
        time_limit=0.5,
        n_threads=threads,
    )
    elapsed = time.monotonic() - start
    assert sol.termination == 'time_limit'
    assert sol.time >= 0.5
    # On an idle machine active solve time equals wall-clock time; it never exceeds
    # it by more than a clock tick (Windows samples thread times every 15.6 ms)
    assert sol.time <= elapsed + 0.05
    assert 0.4 < elapsed < 3.0
