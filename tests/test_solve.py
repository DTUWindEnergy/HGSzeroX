import itertools

import numpy as np
import pytest

import hgszerox

from .grid import check, grid, linkbits

ROOT = (-1.5, 2.5)


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_solution_uses_available_links_without_crossings(topology):
    VertexC, d2root, links, link_length, crossings = grid(6, 7, ROOT, 0.2)
    capacity = 5
    solution = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=capacity, topology=topology, seed=1,
        nb_iter_no_improvement=1000, max_restarts=0,
    )
    assert solution.feasible
    length = check(solution.groups, d2root, links, link_length, crossings,
                   topology=topology, capacity=capacity)
    assert length == pytest.approx(solution.length)


def test_radial_subtrees_start_from_the_shorter_feeder():
    VertexC, d2root, links, link_length, crossings = grid(4, 5, ROOT)
    solution = hgszerox.solve(VertexC, d2root, links, link_length,
                               crossing_pairs=crossings, capacity=4, seed=1,
                               nb_iter_no_improvement=500, max_restarts=0)
    for group in solution.groups:
        assert d2root[group[0]] <= d2root[group[-1]]


@pytest.mark.parametrize('max_dom', [0, 2])
def test_pool_keeps_the_solutions_few_others_dominate(max_dom):
    VertexC, d2root, links, link_length, crossings = grid(6, 6, ROOT, 0.1)
    bm = hgszerox.link_blockmap(VertexC, links, nb_roots=1, packed=False)
    solution = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=5, seed=1, nb_iter_no_improvement=1000, max_restarts=0,
        pool_size=10, pool_max_dominators=max_dom,
    )
    pool = solution.pool
    assert 1 <= len(pool) <= 10
    assert pool[0].length == pytest.approx(solution.length)
    lengths = [entry.length for entry in pool]
    assert lengths == sorted(lengths)
    link_to_idx = {frozenset(uv): e for e, uv in enumerate(links.tolist())}
    for i, a in enumerate(pool):
        check(a.groups, d2root, links, link_length, crossings, capacity=5)
        expected_blk = sum(
            int(bm[link_to_idx[frozenset((x, y))], 0].sum())
            for g in a.groups for x, y in itertools.pairwise(g)
        )
        assert a.blockage == (expected_blk,)
        dominating = sum(
            b.length <= a.length + 1e-5
            and all(bx <= ax for bx, ax in zip(b.blockage, a.blockage))
            for j, b in enumerate(pool) if i != j
        )
        assert dominating <= max_dom


def test_bounds_on_groups_and_loads():
    VertexC, d2root, links, link_length, crossings = grid(5, 5, ROOT, 0.3, seed=7)
    solution = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=5, balanced=True, feeders_lb=5, feeders_ub=5, seed=1,
        nb_iter_no_improvement=1000, max_restarts=0,
    )
    assert len(solution.groups) == 5
    check(solution.groups, d2root, links, link_length, crossings,
          capacity=5, balanced=True)


def test_unequal_inflow():
    VertexC, d2root, links, link_length, crossings = grid(4, 5, ROOT)
    inflow = [1 + t % 3 for t in range(20)]
    solution = hgszerox.solve(VertexC, d2root, links, link_length, crossing_pairs=crossings,
                               inflow=inflow, capacity=7, seed=1,
                               nb_iter_no_improvement=500, max_restarts=0)
    check(solution.groups, d2root, links, link_length, crossings,
          capacity=7, inflow=inflow)


def test_terminal_without_feeder_is_inside_its_subtree():
    VertexC, d2root, links, link_length, crossings = grid(4, 4, ROOT)
    d2root = d2root.copy()
    d2root[[0, 4, 8, 12]] = np.inf
    solution = hgszerox.solve(VertexC, d2root, links, link_length,
                               crossing_pairs=crossings, capacity=6, seed=1,
                               nb_iter_no_improvement=500, max_restarts=0)
    assert solution.feasible
    assert np.isfinite(check(solution.groups, d2root, links, link_length, crossings,
                             capacity=6))


def test_initial_solutions_are_validated():
    VertexC, d2root, links, link_length, crossings = grid(2, 3, (1.0, -1.0))
    kwargs = {
        'crossing_pairs': crossings, 'capacity': 3, 'seed': 1,
        'nb_iter_no_improvement': 100, 'max_restarts': 0,
    }
    T = len(d2root)
    valid = linkbits(links, T, [[0, 1, 2], [3, 4, 5]])
    crossing = linkbits(links, T, [[0, 4], [1, 3], [2, 5]])
    solution = hgszerox.solve(VertexC, d2root, links, link_length,
                               initial_linkbits=[valid], **kwargs)
    assert solution.feasible
    with pytest.raises(hgszerox.InitialSolutionError, match=r'initial_linkbits\[0\]:.*crossing'):
        hgszerox.solve(VertexC, d2root, links, link_length,
                        initial_linkbits=[crossing], **kwargs)
    with pytest.raises(hgszerox.InitialSolutionError, match=r'initial_linkbits\[0\]:'):
        hgszerox.solve(VertexC, d2root, links, link_length,
                        initial_linkbits=[b'\xff'], **kwargs)


def test_ring_feeder_bounds_round_to_even_counts():
    VertexC, d2root, links, link_length, crossings = grid(2, 4, ROOT)
    kwargs = {
        'crossing_pairs': crossings, 'capacity': 4, 'topology': 'ringed',
        'seed': 1, 'nb_iter_no_improvement': 100, 'max_restarts': 0,
    }
    solution = hgszerox.solve(VertexC, d2root, links, link_length,
                               feeders_lb=3, feeders_ub=5, **kwargs)
    assert solution.feasible and solution.feeders_shortfall == 0
    assert len(solution.groups) == 2
    with pytest.raises(ValueError, match='even'):
        hgszerox.solve(VertexC, d2root, links, link_length,
                        feeders_lb=3, feeders_ub=3, **kwargs)


def test_malformed_problems_are_rejected():
    VertexC, d2root, links, link_length, _crossings = grid(2, 2, (0.5, -1.0))
    with pytest.raises(ValueError, match='feeder bounds'):
        hgszerox.solve(
            VertexC, d2root, links, link_length, capacity=2, feeders_ub=1
        )
    with pytest.raises(ValueError, match='crossing'):
        hgszerox.solve(VertexC, d2root, links, link_length, capacity=2,
                        crossing_pairs=[[0, 99]])
    with pytest.raises(ValueError, match='topology'):
        hgszerox.solve(VertexC, d2root, links, link_length, capacity=2,
                        topology='branched')
    with pytest.raises(TypeError, match='Unknown algorithm parameters'):
        hgszerox.solve(VertexC, d2root, links, link_length, capacity=2, nb_iters=1)


def test_infeasible_outcome_is_reported():
    # Two terminals with links only to each other, neither with a feeder
    VertexC = np.array([(0.0, 0.0), (1.0, 0.0), (0.5, -1.0)])
    solution = hgszerox.solve(VertexC, [np.inf, np.inf], [(0, 1)], [1.0],
                               capacity=2, seed=1, nb_iter_no_improvement=50,
                               max_restarts=0)
    assert not solution.feasible
    assert solution.n_unavailable >= 1
    assert len(solution.pool) == 0


def test_unlimited_singletons():
    xy = np.array([(i, 1.0) for i in range(7)] + [(0.0, 0.0)])
    lengths = np.ones(7)
    for threads in (1, 2):
        result = hgszerox.solve(
            xy, lengths, [], [], capacity=7,
            seed=2, num_threads=threads, nb_iter_no_improvement=10, max_restarts=0,
        )
        assert result.feasible and sorted(result.groups) == [[i] for i in range(7)]
        assert result.discovery_time <= result.time
        assert result.termination == 'no_improvement'


@pytest.mark.parametrize('threads', [1, 2])
def test_one_terminal_is_solved_directly(threads):
    result = hgszerox.solve(
        [[0.0, 1.0], [0.0, 0.0]],
        [3.0],
        [],
        [],
        topology='ringed',
        capacity=1,
        num_threads=threads,
        max_restarts=0,
    )
    assert result.feasible and result.length == 6 and result.termination == 'singleton'


def test_weighted_ring_requires_a_feasible_open_point():
    args = (
        [[0.0, 1.0], [1.0, 1.0], [2.0, 1.0], [0.0, 0.0]],
        [1.0, 1.0, 1.0],
        [[0, 1], [1, 2]],
        [1.0, 1.0],
    )
    opts = {
        'topology': 'ringed', 'feeders_ub': 2, 'capacity': 3,
        'nb_iter_no_improvement': 5, 'max_restarts': 0,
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
        {'nb_iter_penalty_management': 0, 'max_restarts': 0},
        {'nb_iter_no_improvement': 0, 'max_restarts': 0},
        {'min_rel_improvement': -0.1, 'max_restarts': 0},
        {'min_rel_improvement': 1.0, 'max_restarts': 0},
        {'max_iter': -1, 'max_restarts': 0},
        {'max_restarts': -2},
        {'max_restarts': -1, 'max_iter': 0, 'time_limit': 0.0},
        {'nb_iter_traces': 0, 'max_restarts': 0},
        {'mu': 0, 'max_restarts': 0},
    ],
)
def test_invalid_options_raise(bad):
    with pytest.raises(ValueError):
        hgszerox.solve(
            [[0.0, 1.0], [0.0, 0.0]], [1.0], [], [], capacity=1, **bad
        )


def test_reverse_of_tied_radial_path_keeps_both_feeders():
    links = [[0, 1]]
    result = hgszerox.solve(
        [[0.0, 1.0], [1.0, 0.0], [0.0, 0.0]],
        [1.0, 1.0],
        links,
        [1.0],
        capacity=2,
        feeders_ub=1,
        initial_linkbits=[linkbits(links, 2, [[0, 1]]), linkbits(links, 2, [[1, 0]])],
        time_limit=1e-12,
    )
    assert {entry.groups[0][0] for entry in result.pool} == {0, 1}


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_linkbits_export_and_warmstart_roundtrip(topology):
    VertexC, d2root, links, link_length, crossings = grid(4, 5, ROOT, 0.1)
    cap = 5
    n_link_bits = len(links) + len(d2root)
    sol = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=cap, topology=topology,
        seed=1, nb_iter_no_improvement=300, max_restarts=0,
    )
    assert sol.feasible and sol.linkbits is not None
    assert len(sol.linkbits) == (n_link_bits + 7) // 8
    assert sol.pool[0].linkbits == sol.linkbits

    seeded = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=cap, topology=topology,
        initial_linkbits=[sol.linkbits], seed=2,
        nb_iter_no_improvement=300, max_restarts=0,
    )
    assert seeded.feasible and seeded.length <= sol.length + 1e-6

    with pytest.raises(ValueError, match='Input linkbits'):
        hgszerox.solve(
            VertexC, d2root, links, link_length, crossing_pairs=crossings,
            capacity=cap, topology=topology,
            initial_linkbits=[b'\xff'], seed=1,
            nb_iter_no_improvement=10, max_restarts=0,
        )


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_multi_root_solve_and_linkbits_roundtrip(topology):
    VertexC, _, links, link_length, crossings = grid(4, 6, ROOT, 0.1)
    T = len(VertexC) - 1
    roots = np.array([[-1.5, 1.5], [6.5, 1.5]])
    vc_mr = np.vstack((VertexC[:T], roots))
    d2root = np.hypot(
        vc_mr[:T, 0:1] - roots[:, 0],
        vc_mr[:T, 1:2] - roots[:, 1],
    )
    sol = hgszerox.solve(
        vc_mr, d2root, links, link_length, crossing_pairs=crossings,
        capacity=4, topology=topology,
        seed=1, nb_iter_no_improvement=300, max_restarts=0,
    )
    assert sol.feasible and sol.linkbits is not None
    assert len(sol.group_roots) == len(sol.groups)
    used_roots = (
        {r for pair in sol.group_roots for r in pair}
        if topology == 'ringed'
        else set(sol.group_roots)
    )
    assert used_roots == {0, 1}
    # Verify terminal-major feeder bit layout: E + t * R + r
    E = len(links)
    raw = sol.linkbits
    def bit_set(pos):
        return bool(raw[pos >> 3] & (0x80 >> (pos & 7)))
    for grp, r_info in zip(sol.groups, sol.group_roots):
        if topology == 'ringed':
            r_first, r_last = r_info
            assert bit_set(E + grp[0] * 2 + r_first)
            assert bit_set(E + grp[-1] * 2 + r_last)
        else:
            assert bit_set(E + grp[0] * 2 + r_info)
    seeded = hgszerox.solve(
        vc_mr, d2root, links, link_length, crossing_pairs=crossings,
        capacity=4, topology=topology,
        initial_linkbits=[sol.linkbits], seed=2,
        nb_iter_no_improvement=300, max_restarts=0,
    )
    assert seeded.feasible and seeded.length <= sol.length + 1e-6


def test_infinite_link_length_marks_unavailable_link():
    VertexC, d2root, links, link_length, crossings = grid(4, 4, ROOT, 0.1)
    sol_all = hgszerox.solve(
        VertexC, d2root, links, link_length, crossing_pairs=crossings,
        capacity=5, seed=1, nb_iter_no_improvement=300, max_restarts=0,
    )
    assert sol_all.feasible
    used_edges = {
        tuple(sorted((a, b)))
        for g in sol_all.groups
        for a, b in itertools.pairwise(g)
    }
    used_idx = next(
        i for i, e in enumerate(links.tolist()) if tuple(sorted(e)) in used_edges
    )
    masked = link_length.copy()
    masked[used_idx] = np.inf
    masked_edge = tuple(sorted(links[used_idx].tolist()))
    sol_repaired = hgszerox.solve(
        VertexC, d2root, links, masked, crossing_pairs=crossings,
        initial_linkbits=[sol_all.linkbits],
        capacity=5, seed=1, max_iter=1, max_restarts=0, autotune=False,
    )
    assert sol_repaired.feasible and sol_repaired.n_unavailable == 0
    assert sol_repaired.n_crossings == 0
    repaired_edges = {
        tuple(sorted((a, b)))
        for g in sol_repaired.groups
        for a, b in itertools.pairwise(g)
    }
    assert masked_edge not in repaired_edges

    # Unrepairable +inf link warmstart is never reported feasible
    tiny_vc = np.array([[0.0, 0.0], [1.0, 0.0], [0.5, -1.0]])
    tiny_d2r = np.hypot(*(tiny_vc[:2] - tiny_vc[2]).T)
    tiny_links = np.array([[0, 1]])
    sol_unfeas = hgszerox.solve(
        tiny_vc, tiny_d2r, tiny_links, np.array([np.inf]),
        capacity=2, feeders_ub=1,
        initial_linkbits=[linkbits(tiny_links, 2, [[0, 1]], [0])],
        max_iter=1, max_restarts=0, seed=1,
    )
    assert not sol_unfeas.feasible and sol_unfeas.n_unavailable > 0


@pytest.mark.parametrize('topology', ['radial', 'ringed'])
def test_multi_root_per_root_bounds(topology):
    VertexC, _, links, link_length, crossings = grid(4, 6, ROOT, 0.1)
    T = len(VertexC) - 1
    roots = np.array([[-1.5, 1.5], [6.5, 1.5]])
    vc_mr = np.vstack((VertexC[:T], roots))
    d2root = np.hypot(
        vc_mr[:T, 0:1] - roots[:, 0],
        vc_mr[:T, 1:2] - roots[:, 1],
    )
    fpg = 2 if topology == 'ringed' else 1
    sol = hgszerox.solve(
        vc_mr, d2root, links, link_length, crossing_pairs=crossings,
        capacity=4, topology=topology,
        root_feeders_lb=[0, 2 * fpg],
        root_feeders_ub=[2 * fpg, None],
        root_capacity=[8, 20],
        seed=1, nb_iter_no_improvement=600, max_restarts=0,
    )
    assert sol.feasible
    assert sol.root_feeders_violation == 0
    assert sol.root_load_violation == 0.0
    feeders = [0, 0]
    for grp, r_info in zip(sol.groups, sol.group_roots):
        if topology == 'ringed':
            r0, r1 = r_info
            feeders[r0] += 1
            feeders[r1] += 1
        else:
            feeders[r_info] += 1
    assert feeders[0] <= 2 * fpg and feeders[1] >= 2 * fpg
    assert len(sol.ring_splits) == (len(sol.groups) if topology == 'ringed' else 0)
    if topology == 'ringed':
        loads = [0, 0]
        for grp, (r0, r1), sp in zip(sol.groups, sol.group_roots, sol.ring_splits):
            loads[r0] += sp
            loads[r1] += len(grp) - sp
        assert loads[0] <= 8 and loads[1] <= 20
        assert sum(loads) == T
