# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

import itertools
import math

import numpy as np
import pytest

import hgszerox

from . import instances
from .checks import check
from .grid import grid, linkbits

ROOT = (-1.5, 2.5)


def _end_roots(group_roots, topology):
    """Roots of the first and last terminals of each group."""
    if topology == 'ringed':
        return [tuple(r) for r in group_roots]
    return [(r, r) for r in group_roots]


@pytest.mark.parametrize('name', ['cazzaro_2022', 'neart'])
@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_solution_uses_available_links_without_crossings(name, topology):
    problem = instances.load(name)
    solution = hgszerox.solve(
        **problem,
        capacity=5,
        topology=topology,
        seed=1,
        n_iter_no_improvement=500,
        max_restarts=0,
    )
    assert solution.feasible and solution.n_crossings == 0
    length = check(solution, problem, topology=topology, capacity=5)
    assert length == pytest.approx(solution.length)


def test_radial_subtrees_start_from_the_shorter_feeder():
    problem = instances.load('cazzaro_2022')
    d2root = problem['d2root'][:, 0]
    solution = hgszerox.solve(
        **problem, capacity=4, seed=1, n_iter_no_improvement=500, max_restarts=0
    )
    for group in solution.groups:
        assert d2root[group[0]] <= d2root[group[-1]]


@pytest.mark.parametrize('max_dominators', [0, 3])
def test_pool_keeps_the_solutions_few_others_dominate(max_dominators):
    problem = instances.load('cazzaro_2022')
    # the terminals that each link blocks from the single root
    blockmap = hgszerox.link_blockmap(
        problem['coords'],
        problem['links'],
        n_roots=1,
        blockage_targets=problem.get('blockage_targets'),
        packed=False,
    )[:, 0]
    solution = hgszerox.solve(
        **problem,
        capacity=5,
        seed=1,
        n_iter_no_improvement=1000,
        max_restarts=0,
        pool_size=10,
        pool_max_dominators=max_dominators,
    )
    pool = solution.pool
    assert 1 <= len(pool) <= 10
    assert pool[0].length == pytest.approx(solution.length)
    assert pool[0].blockage == solution.blockage
    lengths = [entry.length for entry in pool]
    assert lengths == sorted(lengths)
    T = len(problem['d2root'])
    link_idx = {frozenset(pair): e for e, pair in enumerate(problem['links'].tolist())}
    max_observed_dominators = 0
    for i, a in enumerate(pool):
        check(a, problem, capacity=5)
        fed_mask = np.zeros(T, dtype=np.bool_)
        fed_mask[[g[0] for g in a.groups]] = True
        expected_blk = sum(
            int((blockmap[link_idx[frozenset((x, y))]] & fed_mask).sum())
            for g in a.groups
            for x, y in itertools.pairwise(g)
        )
        assert a.blockage == (expected_blk,)
        dominating = sum(
            b.length <= a.length + 1e-5
            and all(br <= ar for br, ar in zip(b.blockage, a.blockage))
            for j, b in enumerate(pool)
            if i != j
        )
        max_observed_dominators = max(max_observed_dominators, dominating)
    assert max_observed_dominators == max_dominators


def test_bounds_on_feeders_and_loads():
    problem = instances.load('toy')
    solution = hgszerox.solve(
        **problem,
        capacity=5,
        balanced=True,
        feeders_lb=3,
        feeders_ub=3,
        seed=1,
        n_iter_no_improvement=1000,
        max_restarts=0,
    )
    assert len(solution.groups) == 3
    check(solution, problem, capacity=5, balanced=True)


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_unequal_inflow(topology):
    problem = instances.load('triborkum')
    assert len(set(problem['inflow'].tolist())) > 1
    solution = hgszerox.solve(
        **problem, topology=topology, seed=1, n_iter_no_improvement=500, max_restarts=0
    )
    assert solution.feasible
    check(
        solution,
        problem,
        topology=topology,
        capacity=problem['capacity'],
        inflow=problem['inflow'],
    )


def test_unequal_inflow_and_root_capacities_keep_rings_at_one_root():
    problem = instances.load('walneyext')
    inflow, capacity = problem['inflow'], problem['capacity']
    limit = int(0.6 * inflow.sum())
    sol = hgszerox.solve(
        **problem,
        topology='ringed',
        root_capacity=[limit, None],
        seed=1,
        n_iter_no_improvement=500,
        max_restarts=0,
    )
    assert sol.feasible
    check(sol, problem, topology='ringed', capacity=capacity, inflow=inflow)
    assert all(first == last for first, last in sol.group_roots)
    load0 = sum(
        int(inflow[g].sum()) for g, (r, _) in zip(sol.groups, sol.group_roots) if r == 0
    )
    assert load0 <= limit


def test_terminal_without_feeder_is_inside_its_subtree():
    problem = instances.load('cazzaro_2022')
    T, E = len(problem['d2root']), len(problem['links'])
    problem['unavailable'] = np.union1d(problem['unavailable'], E + np.arange(0, T, 4))
    solution = hgszerox.solve(
        **problem, capacity=6, seed=1, n_iter_no_improvement=500, max_restarts=0
    )
    assert solution.feasible
    assert np.isfinite(check(solution, problem, capacity=6))


def test_initial_linkbits_are_validated():
    coords, d2root, links, link_length, crossings = grid(2, 3, (1.0, -1.0))
    T = len(d2root)
    kwargs = {
        'crossing_pairs': crossings,
        'capacity': 3,
        'seed': 1,
        'n_iter_no_improvement': 100,
        'max_restarts': 0,
    }
    valid = linkbits(links, T, [[0, 1, 2], [3, 4, 5]])
    solution = hgszerox.solve(
        coords, d2root, links, link_length, initial_linkbits=[valid], **kwargs
    )
    assert solution.feasible
    assert issubclass(hgszerox.InitialSolutionError, ValueError)
    # The diagonals 0-4 and 1-3 cross
    crossing = linkbits(links, T, [[0, 4], [1, 3], [2, 5]])
    with pytest.raises(
        hgszerox.InitialSolutionError, match=r'^initial_linkbits\[1\]: .*crossing'
    ):
        hgszerox.solve(
            coords,
            d2root,
            links,
            link_length,
            initial_linkbits=[valid, crossing],
            **kwargs,
        )
    # Terminal 5 is left without a path to the root
    with pytest.raises(hgszerox.InitialSolutionError, match='terminal 5'):
        hgszerox.solve(
            coords,
            d2root,
            links,
            link_length,
            initial_linkbits=[linkbits(links, T, [[0, 1, 2], [3, 4]])],
            **kwargs,
        )
    # An invalid option is not blamed on a valid initial solution
    with pytest.raises(ValueError) as excinfo:
        hgszerox.solve(
            coords,
            d2root,
            links,
            link_length,
            initial_linkbits=[valid],
            **{**kwargs, 'time_limit': -1.0},
        )
    assert not isinstance(excinfo.value, hgszerox.InitialSolutionError)


def test_ring_feeder_bounds_round_to_even_counts():
    coords, d2root, links, link_length, crossings = grid(2, 4, ROOT)
    kwargs = {
        'crossing_pairs': crossings,
        'capacity': 4,
        'topology': 'ringed',
        'seed': 1,
        'n_iter_no_improvement': 100,
        'max_restarts': 0,
    }
    # 3 feeder links round up to the 4 of two rings, 5 down to the same 4
    solution = hgszerox.solve(
        coords, d2root, links, link_length, feeders_lb=3, feeders_ub=5, **kwargs
    )
    assert solution.feasible and solution.feeders_shortfall == 0
    assert len(solution.groups) == 2
    with pytest.raises(ValueError, match='even'):
        hgszerox.solve(
            coords, d2root, links, link_length, feeders_lb=3, feeders_ub=3, **kwargs
        )


def test_per_root_feeder_bounds_bound_the_feeders_over_all_roots():
    T = 8
    roots = np.array([[-1.0, 0.0], [T, 0.0]])
    coords = np.vstack(([(x, 0.0) for x in range(T)], roots))
    d2root = np.hypot(coords[:T, 0:1] - roots[:, 0], coords[:T, 1:2] - roots[:, 1])
    links = np.array([(t, t + 1) for t in range(T - 1)])
    args = (coords, d2root, links, np.ones(T - 1))
    kwargs = {
        'capacity': 2,
        'topology': 'ringed',
        'max_iter': 100,
        'max_restarts': 0,
        'seed': 1,
    }
    # The per-root maximums allow 6 feeder links, fewer than the 8 required
    with pytest.raises(ValueError, match='rootFeedersMax'):
        hgszerox.solve(*args, feeders_lb=8, root_feeders_ub=[3, 3], **kwargs)
    with pytest.raises(ValueError, match='rootFeedersMin'):
        hgszerox.solve(*args, feeders_ub=4, root_feeders_lb=[3, 3], **kwargs)
    # Rings between the two roots give each one feeder link: odd per-root bounds stand
    solution = hgszerox.solve(*args, root_feeders_ub=[3, 3], **kwargs)
    assert solution.feasible
    # With unequal inflow and root capacities, rings stay at a single root
    with pytest.raises(ValueError, match='root 0'):
        hgszerox.solve(
            *args,
            inflow=[2] + [1] * (T - 1),
            root_capacity=[9, 9],
            root_feeders_lb=[1, 0],
            root_feeders_ub=[1, None],
            **kwargs,
        )


def test_crossing_pairs_and_triples_allow_one_link_each():
    problem = instances.load('neart')
    pairs, triples = problem['crossing_pairs'], problem['crossing_triples']
    assert (triples[:, 2] >= 0).any() and (triples[:, 2] < 0).any()
    solution = hgszerox.solve(
        **problem, capacity=5, seed=1, n_iter_no_improvement=500, max_restarts=0
    )
    assert solution.feasible and solution.n_crossings == 0
    check(solution, problem, capacity=5)  # one link used of a pair or triple

    # The structure of the crossings is required
    delaunay = pairs[:, 0]
    in_two = next(
        e
        for e in np.unique(triples[triples >= 0])
        if np.count_nonzero(triples == e) == 2
    )
    other = next(e for e, f in pairs.tolist() if f != in_two)
    for bad, match in [
        (
            {'crossing_pairs': [*pairs, [delaunay[0], delaunay[1]]]},
            'more than one crossing pair',
        ),
        (
            {'crossing_triples': [*triples, [in_two, other, -1]]},
            'more than two crossing triples',
        ),
        (
            {'crossing_triples': [*triples, [triples[0, 0], triples[0, 1], -1]]},
            'cross in more than one',
        ),
    ]:
        with pytest.raises(ValueError, match=match):
            hgszerox.solve(**{**problem, **bad}, capacity=5, max_iter=1)


def test_malformed_problems_are_rejected():
    coords, d2root, links, link_length, _crossings = grid(2, 2, (0.5, -1.0))
    with pytest.raises(ValueError, match='feeder link bounds'):
        hgszerox.solve(coords, d2root, links, link_length, capacity=2, feeders_ub=1)
    with pytest.raises(ValueError, match='crossing'):
        hgszerox.solve(
            coords, d2root, links, link_length, capacity=2, crossing_pairs=[[0, 99]]
        )
    with pytest.raises(ValueError, match='topology'):
        hgszerox.solve(
            coords, d2root, links, link_length, capacity=2, topology='branched'
        )
    with pytest.raises(TypeError, match='Unknown algorithm parameters'):
        hgszerox.solve(coords, d2root, links, link_length, capacity=2, n_iters=1)


def test_infeasible_outcome_is_reported():
    # Two terminals with links only to each other, neither with a feeder link
    coords = np.array([(0.0, 0.0), (1.0, 0.0), (0.5, -1.0)])
    solution = hgszerox.solve(
        coords,
        [1.2, 1.2],
        [(0, 1)],
        [1.0],
        unavailable=[1, 2],
        capacity=2,
        seed=1,
        n_iter_no_improvement=50,
        max_restarts=0,
    )
    assert not solution.feasible
    assert solution.n_unavailable >= 1
    assert len(solution.pool) == 0


def test_unlinked_terminals_are_singletons():
    xy = np.array([(i, 1.0) for i in range(7)] + [(0.0, 0.0)])
    for threads in (1, 2):
        result = hgszerox.solve(
            xy,
            np.ones(7),
            [],
            [],
            capacity=7,
            seed=2,
            n_threads=threads,
            n_iter_no_improvement=10,
            max_restarts=0,
        )
        assert result.feasible and sorted(result.groups) == [[i] for i in range(7)]
        assert result.discovery_time <= result.time
        assert result.termination == 'no_improvement'
        assert result.n_restarts == 0 and result.discovery_restart == 0
        assert 0 <= result.discovery_iter <= result.iterations


@pytest.mark.parametrize('threads', [1, 2])
def test_one_terminal_is_solved_directly(threads):
    result = hgszerox.solve(
        [[0.0, 1.0], [0.0, 0.0]],
        [3.0],
        [],
        [],
        topology='ringed',
        capacity=1,
        n_threads=threads,
        max_restarts=0,
    )
    assert result.feasible and result.length == 6 and result.termination == 'singleton'
    assert result.iterations == result.n_restarts == 0
    assert result.discovery_iter == result.discovery_restart == 0


def test_weighted_ring_requires_a_feasible_open_point():
    args = (
        [[0.0, 1.0], [1.0, 1.0], [2.0, 1.0], [0.0, 0.0]],
        [1.0, 1.0, 1.0],
        [[0, 1], [1, 2]],
        [1.0, 1.0],
    )
    opts = {
        'topology': 'ringed',
        'feeders_ub': 2,
        'capacity': 3,
        'n_iter_no_improvement': 5,
        'max_restarts': 0,
    }
    assert not hgszerox.solve(*args, inflow=[2, 2, 2], **opts).feasible
    result = hgszerox.solve(*args, inflow=[3, 1, 2], **opts)
    assert result.feasible
    (group,) = result.groups
    (split,) = result.ring_splits
    assert sum([3, 1, 2][t] for t in group[:split]) == 3


@pytest.mark.parametrize(
    'bad',
    [
        {'n_iter_penalty_management': 0, 'max_restarts': 0},
        {'n_iter_no_improvement': 0, 'max_restarts': 0},
        {'min_rel_improvement': -0.1, 'max_restarts': 0},
        {'min_rel_improvement': 1.0, 'max_restarts': 0},
        {'max_restarts': -2, 'max_iter': 10},
        {'max_restarts': -1, 'max_iter': 0, 'time_limit': 0.0},
        {'max_iter': -1, 'max_restarts': 0},
        {'n_iter_traces': 0, 'max_restarts': 0},
        {'subpop_size': 0, 'max_restarts': 0},
        {'grace_period': -1, 'max_restarts': 0},
        {'subpop_size': 20, 'grace_period': 20, 'max_restarts': 0},
        {'pool_max_dominators': -1, 'max_restarts': 0},
        {'time_limit': -1.0, 'max_restarts': 0},
    ],
)
def test_invalid_options_raise(bad):
    with pytest.raises(ValueError):
        hgszerox.solve([[0.0, 1.0], [0.0, 0.0]], [1.0], [], [], capacity=1, **bad)


def test_reverse_of_tied_radial_path_keeps_both_feeders():
    result = hgszerox.solve(
        [[0.0, 1.0], [1.0, 0.0], [0.0, 0.0]],
        [1.0, 1.0],
        [[0, 1]],
        [1.0],
        capacity=2,
        feeders_ub=1,
        initial_linkbits=[
            linkbits([[0, 1]], 2, [[0, 1]]),
            linkbits([[0, 1]], 2, [[1, 0]]),
        ],
        time_limit=1e-12,
    )
    assert {entry.groups[0][0] for entry in result.pool} == {0, 1}


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_linkbits_export_and_warmstart_roundtrip(topology):
    problem = instances.load('cazzaro_2022')
    p = {**problem, 'capacity': 5, 'topology': topology}
    sol = hgszerox.solve(**p, seed=1, n_iter_no_improvement=300, max_restarts=0)
    assert sol.feasible and sol.linkbits is not None
    E, T = len(problem['links']), len(problem['d2root'])
    assert len(sol.linkbits) == (E + T + 7) // 8
    assert sol.pool[0].linkbits == sol.linkbits

    warm = hgszerox.solve(
        **p,
        initial_linkbits=[sol.linkbits],
        seed=2,
        n_iter_no_improvement=300,
        max_restarts=0,
    )
    assert warm.feasible and warm.length <= sol.length + 1e-6

    with pytest.raises(hgszerox.InitialSolutionError, match='Input linkbits'):
        hgszerox.solve(
            **p,
            initial_linkbits=[b'\xff'],
            seed=1,
            n_iter_no_improvement=10,
            max_restarts=0,
        )


@pytest.mark.parametrize('name', ['neart', 'morayeast'])
@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_multi_root_solve_and_linkbits_roundtrip(name, topology):
    problem = instances.load(name)
    T, R = problem['d2root'].shape
    p = {**problem, 'capacity': 5, 'topology': topology}
    sol = hgszerox.solve(**p, seed=1, n_iter_no_improvement=300, max_restarts=0)
    assert sol.feasible and sol.linkbits is not None
    E = len(problem['links'])
    assert len(sol.linkbits) == (E + T * R + 7) // 8
    assert len(sol.group_roots) == len(sol.groups)
    end_roots = _end_roots(sol.group_roots, topology)
    assert set(itertools.chain.from_iterable(end_roots)) == set(range(R))
    # Verify terminal-major feeder link bit layout: E + t * R + r
    raw = sol.linkbits

    def bit_set(pos):
        return bool(raw[pos >> 3] & (0x80 >> (pos & 7)))

    for grp, (first, last) in zip(sol.groups, end_roots):
        assert bit_set(E + grp[0] * R + first)
        if topology == 'ringed':
            assert bit_set(E + grp[-1] * R + last)
    assert check(sol, problem, topology=topology, capacity=5) == pytest.approx(
        sol.length
    )
    warm = hgszerox.solve(
        **p,
        initial_linkbits=[sol.linkbits],
        seed=2,
        n_iter_no_improvement=300,
        max_restarts=0,
    )
    assert warm.feasible and warm.length <= sol.length + 1e-6


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_multi_root_per_root_bounds(topology):
    problem = instances.load('neart')
    T = len(problem['d2root'])
    capacity = 6
    # An asymmetric split of the 54 terminals: root 0 gets at most 4 feeder links
    # and 20 terminals, root 1 at least 4 feeder links
    sol = hgszerox.solve(
        **problem,
        capacity=capacity,
        topology=topology,
        root_feeders_lb=[0, 4],
        root_feeders_ub=[4, None],
        root_capacity=[20, None],
        seed=1,
        n_iter_no_improvement=600,
        max_restarts=0,
    )
    assert sol.feasible
    assert sol.root_feeders_violation == 0
    assert sol.root_load_violation == 0.0
    check(sol, problem, topology=topology, capacity=capacity)
    # Each arm of a ring between the roots holds at most capacity terminals:
    # each root takes at least len(grp) - capacity, and the rest is free
    feeders, least, free = [0, 0], [0, 0], 0
    for grp, (first, last) in zip(sol.groups, _end_roots(sol.group_roots, topology)):
        feeders[first] += 1
        if topology == 'radial':
            least[first] += len(grp)
            continue
        feeders[last] += 1
        if first == last:
            least[first] += len(grp)
            continue
        for r in (first, last):
            least[r] += max(0, len(grp) - capacity)
        free += len(grp) - 2 * max(0, len(grp) - capacity)
    assert feeders[0] <= 4 and feeders[1] >= 4
    assert least[0] <= 20
    assert sum(least) + free == T


def test_ring_between_two_roots():
    # A row of 6 terminals between two roots: the ring from one root along the
    # row to the other is 7 long, against 12 for the best rings at one root
    T = 6
    roots = np.array([[-1.0, 0.0], [6.0, 0.0]])
    coords = np.vstack(([(x, 0.0) for x in range(T)], roots))
    d2root = np.hypot(coords[:T, 0:1] - roots[:, 0], coords[:T, 1:2] - roots[:, 1])
    links = np.array([(t, t + 1) for t in range(T - 1)])
    link_length = np.ones(len(links))
    kwargs = {
        'capacity': 3,
        'topology': 'ringed',
        'seed': 1,
        'n_iter_no_improvement': 300,
        'max_restarts': 0,
    }
    sol = hgszerox.solve(coords, d2root, links, link_length, **kwargs)
    assert sol.feasible
    assert sol.length == pytest.approx(7.0)
    assert sol.groups == [list(range(T))]
    assert sol.group_roots == [(0, 1)]
    assert sol.ring_splits == [3]
    raw = sol.linkbits
    feeder_bits = [
        (t, r)
        for t in range(T)
        for r in range(2)
        if raw[(len(links) + t * 2 + r) >> 3] & (0x80 >> ((len(links) + t * 2 + r) & 7))
    ]
    assert feeder_bits == [(0, 0), (T - 1, 1)]
    warm = hgszerox.solve(
        coords, d2root, links, link_length, initial_linkbits=[raw], **kwargs
    )
    assert warm.feasible and warm.length == pytest.approx(7.0)

    # The ring meets per-root bounds of a feeder link and 3 terminals at each root
    bounded = hgszerox.solve(
        coords,
        d2root,
        links,
        link_length,
        root_feeders_ub=[1, 1],
        root_capacity=[3, 3],
        initial_linkbits=[raw],
        **kwargs,
    )
    assert bounded.feasible and bounded.length == pytest.approx(7.0)
    assert bounded.group_roots == [(0, 1)]
    assert bounded.ring_splits == [3]

    # With room for 2 terminals at root 0, a ring of 5 opens after its second
    capped = hgszerox.solve(
        coords, d2root, links, link_length, root_capacity=[2, None], **kwargs
    )
    assert capped.feasible and capped.length == pytest.approx(9.0)
    assert capped.groups == [[0, 1, 2, 3, 4], [5]]
    assert capped.ring_splits == [2, 1]

    # No feeder link at root 0 sends the ring back to root 1
    single = hgszerox.solve(
        coords,
        d2root,
        links,
        link_length,
        root_feeders_ub=[0, None],
        **kwargs,
    )
    assert single.feasible and single.length == pytest.approx(12.0)
    assert all(r == (1, 1) for r in single.group_roots)


@pytest.mark.parametrize('threads', [1, 2])
def test_max_iter_triggers_restarts_and_iteration_limit(threads):
    sol = hgszerox.solve(
        **instances.load('toy'),
        capacity=4,
        seed=1,
        n_threads=threads,
        n_iter_no_improvement=150,
        max_iter=500,
        time_limit=0.0,
        verbose=True,
    )
    assert sol.feasible
    assert sol.termination == 'iteration_limit'
    assert 'RESET: CREATING A NEW POPULATION' in sol.log
    assert 'FINISHED AFTER 500 ITERATIONS' in sol.log
    assert sol.iterations == 500
    assert sol.n_restarts == sol.log.count('RESET: CREATING A NEW POPULATION') > 0
    assert 0 <= sol.discovery_restart <= sol.n_restarts
    assert 0 <= sol.discovery_iter <= sol.iterations


@pytest.mark.parametrize('threads', [1, 2])
def test_finite_max_restarts_and_safety_cap(threads):
    sol = hgszerox.solve(
        **instances.load('toy'),
        capacity=4,
        seed=1,
        n_threads=threads,
        n_iter_no_improvement=80,
        max_restarts=2,
        max_iter=10000,
        time_limit=0.0,
        verbose=True,
    )
    assert sol.feasible
    assert sol.termination == 'no_improvement'
    assert sol.log.count('RESET: CREATING A NEW POPULATION') == 2
    assert sol.n_restarts == 2
    assert 0 <= sol.discovery_restart <= 2
    # Each of the 3 populations runs at least n_iter_no_improvement iterations
    assert sol.iterations >= 3 * 80


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_multi_root_blockmap_root_masked_pareto(topology):
    coords, _, links, link_length, crossings = grid(4, 6, ROOT, 0.1)
    T = len(coords) - 1
    R = 2
    roots = np.array([[-1.5, 1.5], [6.5, 1.5]])
    vc_mr = np.vstack((coords[:T], roots))
    d2root = np.hypot(
        vc_mr[:T, 0:1] - roots[:, 0],
        vc_mr[:T, 1:2] - roots[:, 1],
    )
    blockmap_bool = hgszerox.link_blockmap(vc_mr, links, n_roots=R, packed=False)

    sol = hgszerox.solve(
        vc_mr,
        d2root,
        links,
        link_length,
        crossing_pairs=crossings,
        capacity=4,
        topology=topology,
        seed=1,
        n_iter_no_improvement=500,
        max_restarts=0,
        pool_size=20,
        pool_max_dominators=0,
    )
    assert sol.feasible

    link_idx = {frozenset(pair): e for e, pair in enumerate(links.tolist())}
    for i, a in enumerate(sol.pool):
        assert len(a.blockage) == R
        # Only terminals incident on a feeder link can have their feeder link obstructed
        root_masks = np.zeros((R, T), dtype=np.bool_)
        for grp, (first, last) in zip(a.groups, _end_roots(a.group_roots, topology)):
            root_masks[first, grp[0]] = True
            if topology == 'ringed':
                root_masks[last, grp[-1]] = True
        expected = [0] * R
        for grp in a.groups:
            for x, y in itertools.pairwise(grp):
                e = link_idx[frozenset((x, y))]
                for r in range(R):
                    expected[r] += int((blockmap_bool[e, r] & root_masks[r]).sum())
        assert a.blockage == tuple(expected)
        dominating = sum(
            other.length <= a.length + 1e-5
            and all(ob <= ab for ob, ab in zip(other.blockage, a.blockage))
            for j, other in enumerate(sol.pool)
            if i != j
        )
        assert dominating == 0


def test_multi_root_blockmap_cross_root_and_vector_pareto():
    # Cross-root blockage and root masking: link (0, 1) between Root-0 terminals
    # lies on y=1, blocking terminal 2 (0, 2) w.r.t. Root 0 (0, 0) AND blocking
    # terminal 3 (0, -2) w.r.t. Root 1 (0, 4).
    coords = np.array(
        [
            [-1.0, 1.0],
            [1.0, 1.0],
            [0.0, 2.0],
            [0.0, -2.0],
            [0.0, 0.0],
            [0.0, 4.0],
        ]
    )
    d2root = np.array(
        [
            [1.0, 50.0],
            [1.0, 50.0],
            [2.0, 50.0],
            [50.0, 2.0],
        ]
    )
    links = np.array([[0, 1]])
    link_length = np.array([0.5])
    sol = hgszerox.solve(
        coords,
        d2root,
        links,
        link_length,
        capacity=2,
        seed=1,
        max_iter=50,
        max_restarts=0,
        pool_max_dominators=0,
    )
    assert sol.feasible
    assert sol.blockage == (1, 1)

    # Equal-length solutions with complementary per-root blockage (1, 0) and (0, 1)
    # must both survive pool_max_dominators=0 under (R+1)-D Pareto dominance.
    vc_eq = np.array(
        [
            [1.0, -1.0],
            [1.0, 1.0],
            [2.0, 0.0],
            [9.0, -1.0],
            [9.0, 1.0],
            [8.0, 0.0],
            [0.0, 0.0],
            [10.0, 0.0],
        ]
    )
    d2root_eq = np.array(
        [
            [2.0, 20.0],
            [2.0, 20.0],
            [2.0, 20.0],
            [20.0, 2.0],
            [20.0, 2.0],
            [20.0, 2.0],
        ]
    )
    links_eq = np.array([[0, 1], [3, 4]])
    link_length_eq = np.array([2.0, 2.0])
    sol_vec = hgszerox.solve(
        vc_eq,
        d2root_eq,
        links_eq,
        link_length_eq,
        capacity=2,
        feeders_lb=5,
        feeders_ub=5,
        initial_linkbits=[
            linkbits(links_eq, 6, [[0, 1], [2], [3], [4], [5]], [0, 0, 1, 1, 1], R=2),
            linkbits(links_eq, 6, [[0], [1], [2], [3, 4], [5]], [0, 0, 0, 1, 1], R=2),
        ],
        seed=1,
        max_iter=1,
        pool_max_dominators=0,
    )
    assert sol_vec.feasible
    pool_blockages = {entry.blockage for entry in sol_vec.pool}
    assert (1, 0) in pool_blockages and (0, 1) in pool_blockages


def test_autotune_sizes_the_population_for_the_iteration_budget():
    problem = instances.load('toy')

    def tuning(**options):
        return hgszerox.solve(**problem, capacity=4, seed=1, **options).tuning

    assert hgszerox.DEFAULT_ALGO_PARAMS['autotune'] is True
    assert tuning(max_iter=300) == 'short'
    assert tuning(max_iter=1500) == 'medium'
    assert tuning(max_iter=3000) == 'long'
    assert tuning(max_iter=300, autotune=False) == 'off'
    # Without a budget, the population keeps its size
    assert tuning(n_iter_no_improvement=200, max_restarts=0) == 'long'


def test_autotune_ignores_the_given_population_size():
    problem = instances.load('toy')

    def solve(**options):
        return hgszerox.solve(**problem, capacity=4, seed=1, max_iter=300, **options)

    given = {'subpop_size': 10, 'grace_period': 3}
    assert bytes(solve(**given).linkbits) == bytes(solve().linkbits)
    # 300 iterations make it short: the calibrated sizes halved, not the given ones
    log = solve(**given, verbose=True).log
    assert 'subpopulations of 22, grace period 10, 22 initial' in log


def test_autotune_reports_the_iterations_it_expected():
    problem = instances.load('toy')

    def expected(**options):
        solution = hgszerox.solve(**problem, capacity=4, seed=1, **options)
        return solution.tuning_iterations

    assert expected(max_iter=300) == 300
    assert math.isnan(expected(max_iter=300, autotune=False))
    assert math.isinf(expected(n_iter_no_improvement=200, max_restarts=0))
    assert 0 < expected(time_limit=0.05) < math.inf


def test_unavailable_links_behave_as_dropped_links():
    problem = instances.load('cazzaro_2022')
    lengths = problem['link_length']
    E = len(lengths)
    ub = float(np.quantile(lengths, 0.7))
    base_unavailable = problem['unavailable']

    # Variant A: mark links over ub unavailable too (keeping all canonical links and
    # crossings)
    unavailable = np.union1d(base_unavailable, np.flatnonzero(lengths > ub))
    prob_unav = {**problem, 'unavailable': unavailable}

    # Variant B: drop the unavailable links, renumbering crossings and unavailable
    # feeder links
    keep = np.ones(E, dtype=bool)
    keep[unavailable[unavailable < E]] = False
    local_id = np.full(E + 1, -1, dtype=np.int64)
    local_id[:-1][keep] = np.arange(int(keep.sum()))
    pairs = local_id[problem['crossing_pairs']]
    pairs = pairs[(pairs >= 0).all(axis=1)]
    triples = -np.sort(-local_id[problem['crossing_triples']], axis=1)
    triples = triples[(triples >= 0).sum(axis=1) >= 2]
    feeders = base_unavailable[base_unavailable >= E] - E
    prob_drop = {
        **problem,
        'links': problem['links'][keep],
        'link_length': lengths[keep],
        'unavailable': int(keep.sum()) + feeders,
        'crossing_pairs': pairs,
        'crossing_triples': triples,
    }

    opts = {
        'capacity': 6,
        'seed': 7,
        'max_iter': 200,
        'max_restarts': 0,
        'autotune': False,
    }
    # Unavailable links are priced at their lengths, the pairs of dropped links at the
    # straight line: the two searches differ, but neither uses an unavailable link
    sol_unav = hgszerox.solve(**prob_unav, **opts)
    sol_drop = hgszerox.solve(**prob_drop, **opts)
    assert sol_unav.feasible and sol_drop.feasible
    check(sol_unav, prob_unav, capacity=6)
    check(sol_drop, prob_drop, capacity=6)

    # A warm start using an unavailable link is accepted and immediately repaired into a
    # feasible solution
    sol_all = hgszerox.solve(**problem, **opts)
    used_edges = {
        tuple(sorted((a, b))) for g in sol_all.groups for a, b in itertools.pairwise(g)
    }
    used_idx = next(
        e
        for e, (u, v) in enumerate(problem['links'].tolist())
        if tuple(sorted((u, v))) in used_edges
    )
    prob_one = {**problem, 'unavailable': np.union1d(base_unavailable, [used_idx])}
    masked_edge = tuple(sorted(problem['links'][used_idx].tolist()))
    sol_repaired = hgszerox.solve(
        **prob_one,
        initial_linkbits=[sol_all.linkbits],
        capacity=6,
        seed=7,
        max_iter=1,
        max_restarts=0,
        autotune=False,
    )
    assert sol_repaired.feasible and sol_repaired.n_unavailable == 0
    assert sol_repaired.n_crossings == 0
    repaired_edges = {
        tuple(sorted((a, b)))
        for g in sol_repaired.groups
        for a, b in itertools.pairwise(g)
    }
    assert masked_edge not in repaired_edges
    check(sol_repaired, prob_one, capacity=6)

    # An unrepairable warm start (feeders_ub forces using the unavailable link) is never
    # reported feasible
    tiny_vc = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, -1.0]])
    tiny_d2r = np.hypot(*(tiny_vc[:2] - tiny_vc[2]).T)
    tiny_links = np.array([[0, 1]])
    sol_unfeas = hgszerox.solve(
        tiny_vc,
        tiny_d2r,
        tiny_links,
        np.array([1.0]),
        unavailable=[0],
        capacity=2,
        feeders_ub=1,
        initial_linkbits=[linkbits(tiny_links, 2, [[0, 1]], [0])],
        max_iter=1,
        max_restarts=0,
        seed=1,
    )
    assert not sol_unfeas.feasible and sol_unfeas.n_unavailable > 0

    # Negative, infinite and NaN lengths are rejected, and so are unavailable entries
    # out of range
    for bad in (-1.0, -np.inf, np.inf, np.nan):
        bad_len = lengths.copy()
        bad_len[0] = bad
        with pytest.raises(ValueError, match='finite and non-negative'):
            hgszerox.solve(
                **{**problem, 'link_length': bad_len}, capacity=6, max_iter=1
            )
        bad_d2root = problem['d2root'].copy()
        bad_d2root[0] = bad
        with pytest.raises(ValueError, match='finite and non-negative'):
            hgszerox.solve(**{**problem, 'd2root': bad_d2root}, capacity=6, max_iter=1)
    T = len(problem['d2root'])
    for bad in (-1, E + T):
        with pytest.raises(ValueError, match='out of range'):
            hgszerox.solve(**{**problem, 'unavailable': [bad]}, capacity=6, max_iter=1)


def test_link_blockmap_geometry_and_targets():
    # Root 0 at (0, 0), Root 1 at (0, 4).
    coords = np.array(
        [
            [-1.0, 1.0],
            [1.0, 1.0],
            [0.0, 2.0],
            [-2.0, -1.0],
            [0.0, 0.0],  # root 0
            [0.0, 4.0],  # root 1
        ]
    )
    links = np.array([[0, 1], [1, 0], [0, 3]])
    bm_packed = hgszerox.link_blockmap(coords, links, n_roots=2, packed=True)
    bm_bool = hgszerox.link_blockmap(coords, links, n_roots=2, packed=False)
    assert bm_packed.dtype == np.uint8 and bm_packed.shape == (3, 2, 1)
    assert bm_bool.dtype == np.bool_ and bm_bool.shape == (3, 2, 4)
    np.testing.assert_array_equal(
        np.packbits(bm_bool, axis=-1, bitorder='big'), bm_packed
    )
    # Link (0,1) and reversed (1,0) give identical blockage: blocks terminal 2 w.r.t.
    # root 0, none w.r.t. root 1
    np.testing.assert_array_equal(bm_bool[0], bm_bool[1])
    np.testing.assert_array_equal(bm_bool[0, 0], [False, False, True, False])
    np.testing.assert_array_equal(bm_bool[0, 1], [False, False, False, False])

    # Targets: exclude (2, 0), redirect (3, 0) to terminal 2, redirect (0, 0) & (1, 0)
    # to bend (0, 3), an extra row of coords before the roots Bend (0, 3) is blocked by
    # (0, 1) w.r.t. root 0, so both 0 and 1 get blocked!
    coords_bend = np.vstack((coords[:4], [(0.0, 3.0)], coords[4:]))
    targets = np.array(
        [
            [4, 0],  # terminal 0 -> bend 0 for root 0
            [4, 1],  # terminal 1 -> bend 0 for root 0 (shared bend!)
            [-1, 2],  # terminal 2 -> excluded for root 0
            [2, 3],  # terminal 3 -> terminal 2 for root 0
        ],
        dtype=np.int32,
    )
    bm_t = hgszerox.link_blockmap(
        coords_bend,
        links[:1],
        n_roots=2,
        blockage_targets=targets,
        packed=False,
    )
    np.testing.assert_array_equal(bm_t[0, 0], [True, True, False, True])
    np.testing.assert_array_equal(bm_t[0, 1], [False, False, False, False])

    # Empty links returns empty (0, R, ceil(T/8)) / (0, R, T)
    assert hgszerox.link_blockmap(
        coords, np.empty((0, 2), dtype=np.int32), n_roots=2
    ).shape == (0, 2, 1)
    assert hgszerox.link_blockmap(coords, [], n_roots=2, packed=False).shape == (
        0,
        2,
        4,
    )


def test_malformed_blockage_targets_rejected():
    coords, d2root, links, _, _ = grid(2, 3, ROOT, 0.0)
    T = len(d2root)
    with pytest.raises(ValueError, match='integer'):
        hgszerox.link_blockmap(
            coords, links, blockage_targets=np.zeros(T, dtype=np.float64)
        )
    with pytest.raises(ValueError, match='shape'):
        hgszerox.link_blockmap(
            coords, links, blockage_targets=np.zeros((T, 2), dtype=np.int32)
        )
    with pytest.raises(ValueError, match='range'):
        hgszerox.link_blockmap(
            coords, links, blockage_targets=np.full(T, T, dtype=np.int32)
        )
    with pytest.raises(ValueError, match='finite'):
        hgszerox.link_blockmap(
            np.vstack((coords[:T], [(np.nan, 0.0)], coords[T:])),
            links,
            blockage_targets=np.full(T, T, dtype=np.int32),
        )
