"""Grid problems: terminals linked to their horizontal, vertical and diagonal
neighbors, the two diagonals of each cell crossing."""

from itertools import pairwise

import numpy as np


def grid(rows, cols, root, drop_rate=0.0, seed=0):
    """Return (VertexC, d2root, links, link_length, crossing_pairs) of a grid."""
    rng = np.random.default_rng(seed)
    terminals = [(c, r) for r in range(rows) for c in range(cols)]
    VertexC = np.array(terminals + [root], dtype=float)
    d2root = np.hypot(*(VertexC[:-1] - VertexC[-1]).T)
    links, crossing_pairs = [], []

    def id_(r, c):
        return r * cols + c

    for r in range(rows):
        for c in range(cols):
            if c + 1 < cols:
                links.append((id_(r, c), id_(r, c + 1)))
            if r + 1 < rows:
                links.append((id_(r, c), id_(r + 1, c)))
            if r + 1 < rows and c + 1 < cols:
                diagonals = []
                pairs = ((id_(r, c), id_(r + 1, c + 1)), (id_(r, c + 1), id_(r + 1, c)))
                for pair in pairs:
                    if rng.uniform() >= drop_rate:
                        links.append(pair)
                        diagonals.append(len(links) - 1)
                if len(diagonals) == 2:
                    crossing_pairs.append(diagonals)
    links = np.array(links)
    link_length = np.hypot(*(VertexC[links[:, 0]] - VertexC[links[:, 1]]).T)
    return VertexC, d2root, links, link_length, crossing_pairs


def check(solution, d2root, links, link_length, crossing_pairs, *, topology='radial',
          capacity, inflow=None, balanced=False):
    """Check a solution's groups from scratch and return their length."""
    link_of = {}
    for e, (u, v) in enumerate(links.tolist()):
        link_of[u, v] = link_of[v, u] = e
    group_cap = 2 * capacity if topology == 'ringed' else capacity
    seen, used, length = [], set(), 0.0
    loads = []
    for group in solution:
        load = len(group) if inflow is None else sum(inflow[t] for t in group)
        assert load <= group_cap
        loads.append(load)
        seen.extend(group)
        for a, b in pairwise(group):
            e = link_of[a, b]  # only available links
            used.add(e)
            length += link_length[e]
        length += d2root[group[0]]
        if topology == 'ringed':
            length += d2root[group[-1]]
    if balanced and loads:
        assert max(loads) - min(loads) <= 1
    assert sorted(seen) == list(range(len(d2root)))
    for e, f in crossing_pairs:
        assert not (e in used and f in used)
    return length


def linkbits(links, T, groups, roots=None, *, R=1, ringed=False):
    """Pack groups into big-endian linkbits: the links between consecutive
    terminals, then a feeder from each group's first terminal (and, if
    ``ringed``, its last) to its root: ``roots[k]``, a root or a pair of the
    roots of the two ends, root 0 if ``None``."""
    links = np.asarray(links).reshape(-1, 2)
    link_of = {}
    for e, (u, v) in enumerate(links.tolist()):
        link_of[u, v] = link_of[v, u] = e
    E = len(links)
    bits = np.zeros(E + T * R, dtype=np.bool_)
    for k, group in enumerate(groups):
        for a, b in pairwise(group):
            bits[link_of[a, b]] = True
        root = 0 if roots is None else roots[k]
        first, last = root if isinstance(root, tuple) else (root, root)
        bits[E + group[0] * R + first] = True
        if ringed:
            bits[E + group[-1] * R + last] = True
    return np.packbits(bits, bitorder='big').tobytes()
