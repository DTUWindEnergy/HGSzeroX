# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Grid problems, for the tests that build their cases by hand: terminals linked
to their horizontal, vertical and diagonal neighbors, the two diagonals of each
cell crossing (see ``tests.instances`` for OptiWindNet sites)."""

from itertools import pairwise

import numpy as np


def grid(rows, cols, root, drop_rate=0.0, seed=0):
    """Return (coords, d2root, links, link_length, crossing_pairs) of a grid."""
    rng = np.random.default_rng(seed)
    terminals = [(c, r) for r in range(rows) for c in range(cols)]
    coords = np.array(terminals + [root], dtype=float)
    d2root = np.hypot(*(coords[:-1] - coords[-1]).T)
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
    link_length = np.hypot(*(coords[links[:, 0]] - coords[links[:, 1]]).T)
    return coords, d2root, links, link_length, crossing_pairs


def linkbits(links, T, groups, roots=None, *, R=1, ringed=False):
    """Pack groups into big-endian linkbits: the links between consecutive
    terminals, then a feeder link from each group's first terminal (and, if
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
