# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Check solutions from scratch, independently of the solver's evaluation."""

from itertools import pairwise

import numpy as np


def check(solution, problem, *, topology='radial', capacity, inflow=None,
          balanced=False):
    """Check a solution against a problem and return its length.

    Args:
        solution: a ``Solution`` or ``PoolEntry``, whose ``groups`` and
            ``group_roots`` are checked.
        problem: the problem arguments of ``solve`` (see ``tests.instances``).
        topology: ``'radial'`` or ``'ringed'``.
        capacity: load limit of a subtree, or of each arm of a ring.
        inflow: inflow of each terminal (one each if ``None``).
        balanced: whether the group loads are balanced.
    """
    d2root = np.asarray(problem['d2root'], dtype=float)
    d2root = d2root[:, None] if d2root.ndim == 1 else d2root
    T = len(d2root)
    links = np.asarray(problem['links']).tolist()
    link_length = problem['link_length']
    E, R = len(links), d2root.shape[1]
    unavailable = set(np.asarray(problem.get('unavailable', ()), dtype=int).tolist())
    link_of = {}
    for e, (u, v) in enumerate(links):
        if e not in unavailable:
            link_of[u, v] = link_of[v, u] = e
    inflow = [1] * T if inflow is None else list(inflow)
    ringed = topology == 'ringed'
    seen, used, loads, length = [], set(), [], 0.0
    for group, roots in zip(solution.groups, solution.group_roots, strict=True):
        first, last = roots if ringed else (roots, roots)
        load = sum(inflow[t] for t in group)
        assert load <= (2 if ringed else 1) * capacity
        loads.append(load)
        seen.extend(group)
        for a, b in pairwise(group):
            e = link_of[a, b]  # only available links
            used.add(e)
            length += link_length[e]
        assert E + group[0] * R + first not in unavailable
        length += d2root[group[0], first]
        if ringed:
            assert E + group[-1] * R + last not in unavailable
            length += d2root[group[-1], last]
    if balanced and loads:
        assert max(loads) - min(loads) <= 1
    assert sorted(seen) == list(range(T))
    for e, f in problem.get('crossing_pairs', ()):
        assert not (e in used and f in used)
    for triple in problem.get('crossing_triples', ()):
        assert len(used & {e for e in triple if e >= 0}) <= 1
    return length
