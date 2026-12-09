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

from .grid import grid

SEEDS = range(1, 9)
PROBLEM = grid(6, 6, (2.5, -1.0), 0.2)


def solve(seed, **kwargs):
    # nb_iter_no_improvement with max_restarts=0 keeps each run deterministic.
    VertexC, d2root, links, link_length, conflict_pairs = PROBLEM
    lines = []
    solution = hgszerox.solve(
        VertexC, d2root, links, link_length, conflict_pairs=conflict_pairs, capacity=6,
        seed=seed, nb_iter_no_improvement=300, max_restarts=0,
        verbose=True, log_callback=lines.append, **kwargs,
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
    sol, _ = solve(1, num_threads=threads)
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


def test_num_threads_must_be_positive():
    VertexC, d2root, links, link_length, conflict_pairs = PROBLEM
    with pytest.raises(ValueError):
        hgszerox.solve(
            VertexC, d2root, links, link_length, conflict_pairs=conflict_pairs,
            capacity=6, nb_iter_no_improvement=10, max_restarts=0, num_threads=0,
        )


def test_threaded_time_limit_is_wall_clock():
    VertexC, d2root, links, link_length, conflict_pairs = PROBLEM
    start = time.monotonic()
    hgszerox.solve(
        VertexC, d2root, links, link_length, conflict_pairs=conflict_pairs,
        capacity=6, seed=1, nb_iter_no_improvement=10**9, time_limit=0.5, num_threads=2,
    )
    elapsed = time.monotonic() - start
    # Measured as CPU time of the calling thread, which mostly waits on the
    # workers, this limit would be reached far later.
    assert 0.4 < elapsed < 3.0
