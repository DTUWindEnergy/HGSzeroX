"""Python interface of HGSzeroX for capacitated, non-crossing network routing.

A problem has ``R`` roots and ``T`` terminals, numbered from 0. A solution
partitions the terminals into groups: radial subtrees (paths from a root) or
rings (paths from a root to a root). Each group is an ordered sequence of
terminals joined by links and connected to roots by feeders: a subtree by one
feeder, at the end listed first; a ring by one feeder at each end (twice the
same one for a ring of a single terminal at a single root). The two ends of a
ring may be fed by different roots, the link between those roots being implicit
(it is not in ``links`` and adds no length).
"""

from collections.abc import Sequence
from typing import overload

import numpy as np

from . import _core

__all__ = (
    'DEFAULT_ALGO_PARAMS',
    'PoolEntry',
    'PreparedProblem',
    'Solution',
    'link_blockmap',
    'prepare_problem',
    'solve',
    'solve_prepared',
)

PreparedProblem = _core.PreparedProblem

DEFAULT_ALGO_PARAMS = _core.default_algorithm_parameters()
"""Default algorithm parameters, by the names accepted by :func:`solve`."""


def _algorithm_args(overrides):
    unknown = set(overrides) - set(DEFAULT_ALGO_PARAMS)
    if unknown:
        raise TypeError(f'Unknown algorithm parameters: {sorted(unknown)}')
    resolved = {**DEFAULT_ALGO_PARAMS, **overrides}
    return {
        key: type(DEFAULT_ALGO_PARAMS[key])(value) for key, value in resolved.items()
    }


_UNSET = object()


class PoolEntry:
    """A solution of the pool (or the best solution), detached from the solver.

    ``linkbits``, ``groups`` and ``ring_splits`` are materialised lazily on
    first access and cached, so reading only ``length``, ``blockage`` or
    ``linkbits`` never decodes ``groups``.
    """

    __slots__ = (
        '_entry',
        '_group_roots',
        '_groups',
        '_linkbits',
        '_ring_splits',
        'blockage',
        'length',
    )

    def __init__(self, entry):
        self.length = entry.length
        self.blockage = entry.blockage
        self._entry = entry
        self._linkbits = _UNSET
        self._groups = _UNSET
        self._group_roots = _UNSET
        self._ring_splits = _UNSET

    @property
    def linkbits(self) -> bytes | None:
        """Packed big-endian linkbits (E terminal-link bits + T feeder bits), or None."""
        if self._linkbits is _UNSET:
            self._linkbits = self._entry.linkbits
        return self._linkbits

    @property
    def groups(self) -> list[list[int]]:
        """Groups as lists of terminals, each starting from a fed terminal."""
        if self._groups is _UNSET:
            self._groups = self._entry.groups
        return self._groups

    @property
    def group_roots(self) -> list[int] | list[tuple[int, int]]:
        """Root of each subtree, or ``(first, last)`` roots of each ring, in ``groups``."""
        if self._group_roots is _UNSET:
            self._group_roots = self._entry.group_roots
        return self._group_roots

    @property
    def ring_splits(self) -> list[int]:
        """Number of terminals on the first arm of each ring (empty for radial subtrees)."""
        if self._ring_splits is _UNSET:
            self._ring_splits = self._entry.ring_splits
        return self._ring_splits

    def __repr__(self):
        return f'PoolEntry(length={self.length}, blockage={self.blockage})'


class _Pool(Sequence[PoolEntry]):
    """Lazy view of the pool, shortest first; indexing materialises one entry."""

    __slots__ = ('_cache', '_get', '_n')

    def __init__(self, n, get):
        self._n = n
        self._get = get
        self._cache = {}

    def __len__(self):
        return self._n

    @overload
    def __getitem__(self, index: int) -> PoolEntry: ...

    @overload
    def __getitem__(self, index: slice) -> list[PoolEntry]: ...

    def __getitem__(self, index):
        if isinstance(index, slice):
            return [self[i] for i in range(*index.indices(self._n))]
        if index < 0:
            index += self._n
        if not 0 <= index < self._n:
            raise IndexError(index)
        entry = self._cache.get(index)
        if entry is None:
            # setdefault is atomic: threads racing on a miss all get the same object
            entry = self._cache.setdefault(index, PoolEntry(self._get(index)))
        return entry

    def __repr__(self):
        return f'<pool of {self._n}>'


class Solution:
    """Outcome of :func:`solve`.

    Attributes:
        linkbits: packed big-endian ``linkbits`` bytes (``E`` terminal-link bits
            + ``T`` feeder bits) of the best candidate, or ``None`` when the
            candidate is not search-feasible.
        n_link_bits: number of valid bits in ``linkbits`` (0 when ``None``).
        groups: groups of the best feasible solution (see :class:`PoolEntry`),
            or of the candidate with fewest crossings among those satisfying all
            other bounds, then of the best remaining infeasible candidate.
            Decoded lazily from ``linkbits`` when available.
        length: total length of the links and feeders of ``groups``.
        blockage: sum of the blockage of the links of ``groups``.
        feasible: whether ``groups`` is feasible; if not, ``n_crossings``,
            ``n_unavailable``, ``load_violation`` and ``feeders_shortfall``
            count its violations.
        pool: feasible solutions that few others dominate in length and blockage,
            shortest first (the first one being ``groups``), up to ``pool_size``.
        time: [s] active solve time: the CPU time of the solve's threads plus
            the time they spend waiting for each other, averaged over them
            (equals wall-clock time on an idle machine; bounds ``time_limit``).
        ring_splits: number of terminals on the first arm of each ring (see
            :class:`PoolEntry`), matching the orientation of ``groups``.
        discovery_time: active solve time when the returned candidate was recorded.
        discovery_iter: iterations of restart ``discovery_restart`` when the
            returned candidate was recorded (0 for an initial solution or a
            member of that restart's initial population).
        discovery_restart: number of population restarts performed when the
            returned candidate was recorded.
        iterations: total genetic iterations performed across all restarts.
        n_restarts: total population restarts performed.
        tuning_level: population sizing chosen by ``autotune`` (``'short'``,
            ``'medium'``, ``'long'``, or ``'off'``).
        termination: ``'singleton'``, ``'time_limit'``, ``'iteration_limit'``,
            or ``'no_improvement'``.
        log: solver log.
    """

    def __init__(self, result):
        best = PoolEntry(result.best)
        self._best = best
        self.length = best.length
        self.blockage = best.blockage
        self.feasible = result.feasible
        self.n_crossings = result.n_crossings
        self.n_unavailable = result.n_unavailable
        self.load_violation = result.load_violation
        self.feeders_shortfall = result.feeders_shortfall
        self.root_feeders_violation = result.root_feeders_violation
        self.root_load_violation = result.root_load_violation
        self.discovery_time = result.discovery_time
        self.discovery_iter = result.discovery_iter
        self.discovery_restart = result.discovery_restart
        self.n_restarts = result.n_restarts
        self.iterations = result.iterations
        self.tuning_level = result.tuning_level
        self.termination = result.termination
        self.time = result.time
        self.log = result.log
        self.pool = _Pool(result.n_pool, result.pool_member)

    @property
    def linkbits(self) -> bytes | None:
        """Packed big-endian linkbits of the best candidate, or None."""
        return self._best.linkbits

    @property
    def groups(self) -> list[list[int]]:
        """Groups of the best candidate, decoded lazily from linkbits when available."""
        return self._best.groups

    @property
    def group_roots(self) -> list[int] | list[tuple[int, int]]:
        """Root of each subtree, or ``(first, last)`` roots of each ring, in ``groups``."""
        return self._best.group_roots

    @property
    def ring_splits(self) -> list[int]:
        """Ring splits of the best candidate (see :class:`PoolEntry`)."""
        return self._best.ring_splits

    def __repr__(self):
        return (
            f'Solution(length={self.length}, feasible={self.feasible}, '
            f'pool={len(self.pool)})'
        )


def _blockage_target_args(blockage_targets, blockage_coords, nb_terminals, nb_roots):
    """Validate and normalize optional blockage target/coordinate arrays."""
    if blockage_targets is None:
        targets_flat = np.zeros(0, dtype=np.int64)
    else:
        arr = np.asarray(blockage_targets)
        if not np.issubdtype(arr.dtype, np.integer):
            raise ValueError(
                f'blockage_targets must have an integer dtype, got {arr.dtype}'
            )
        if arr.ndim == 1 and nb_roots == 1:
            if arr.shape != (nb_terminals,):
                raise ValueError(
                    f'1D blockage_targets must have shape {(nb_terminals,)}, '
                    f'got {arr.shape}'
                )
        elif arr.ndim == 2:
            expected = (nb_terminals, nb_roots)
            if arr.shape != expected:
                raise ValueError(
                    f'2D blockage_targets must have shape {expected}, got {arr.shape}'
                )
        else:
            raise ValueError(
                'blockage_targets must be 2D (T, R) (or 1D (T,) when R == 1), '
                f'got shape {arr.shape}'
            )
        targets_flat = np.ascontiguousarray(arr, dtype=np.int64).reshape(-1)
    if blockage_coords is None:
        coords_arr = np.zeros((0, 2), dtype=np.float64)
    else:
        coords_arr = np.ascontiguousarray(blockage_coords, dtype=np.float64)
        if coords_arr.size == 0:
            coords_arr = coords_arr.reshape(0, 2)
        elif coords_arr.ndim != 2 or coords_arr.shape[1] != 2:
            raise ValueError(
                f'blockage_coords must have shape (M, 2), got {coords_arr.shape}'
            )
    return targets_flat, coords_arr


def link_blockmap(
    VertexC,
    links,
    nb_roots: int = 1,
    *,
    blockage_targets=None,
    blockage_coords=None,
    packed: bool = True,
) -> np.ndarray:
    """Compute geometric line-of-sight blockage bitmaps for terminal links."""
    if nb_roots < 1:
        raise ValueError(f'nb_roots must be at least 1, got {nb_roots}')
    VertexC = np.ascontiguousarray(VertexC, dtype=np.float64)
    if VertexC.ndim != 2 or VertexC.shape[1] != 2:
        raise ValueError(f'VertexC must have shape (T + R, 2), got {VertexC.shape}')
    T = VertexC.shape[0] - nb_roots
    if T < 1:
        raise ValueError('VertexC must have at least one terminal plus nb_roots roots.')
    links = np.ascontiguousarray(links, dtype=np.int64)
    if links.size == 0:
        links = links.reshape(0, 2)
    elif links.ndim != 2 or links.shape[1] != 2:
        raise ValueError(f'links must have shape (E, 2), got {links.shape}')
    targets_flat, coords_arr = _blockage_target_args(
        blockage_targets, blockage_coords, T, nb_roots
    )
    packed_arr = _core.link_blockmap(
        VertexC, nb_roots, links, targets_flat, coords_arr
    )
    if packed:
        return packed_arr
    if links.shape[0] == 0:
        return np.zeros((0, nb_roots, T), dtype=bool)
    return np.unpackbits(packed_arr, axis=2, count=T, bitorder='big').astype(bool)


def solve(
    VertexC,
    d2root,
    links,
    link_length,
    *,
    capacity: int,
    topology: str = 'radial',
    inflow=None,
    blockage_targets=None,
    blockage_coords=None,
    crossing_pairs=None,
    crossing_triples=None,
    balanced: bool = False,
    feeders_lb: int = 0,
    feeders_ub: int | None = None,
    root_feeders_lb=None,
    root_feeders_ub=None,
    root_capacity=None,
    initial_solutions=None,
    initial_linkbits=None,
    allow_infeasible_initial: bool = False,
    verbose: bool = False,
    log_callback=None,
    **algorithm_parameters,
) -> Solution:
    """Find a short network of groups connecting the terminals to the root.

    Only the given links and the finite feeders may be used, no two links of a
    crossing pair or triple may both be used, and the feeder counts and loads must be
    within the bounds: the search penalizes solutions that break these rules
    and never returns one as feasible.

    Args:
        VertexC: (T + 1, 2) coordinates of the terminals followed by the root.
        d2root: (T,) feeder length of each terminal; ``inf`` if the terminal
            cannot have a feeder.
        links: (E, 2) available links, as pairs of terminals.
        link_length: (E,) length of each link.
        capacity: maximum load of a radial subtree, or of each arm of a ring
            (a ring holds up to ``2 * capacity`` total load).
        topology: ``'radial'`` (subtrees) or ``'ringed'`` (rings).
        inflow: (T,) integer inflow of each terminal (one each if ``None``).
        link_blockage: (E,) blockage of each link (zero if ``None``), the
            second criterion of the pool.
        crossing_pairs: (P, 2) links that cross, each link in at most one
            pair: a Delaunay link and the diagonal of the quadrilateral around
            it.
        crossing_triples: (Q, 3) links that cross pairwise, ``-1`` for a
            missing member, each link in at most two triples: the diagonals
            across the sides of a triangle. No two links may cross in more
            than one pair or triple.
        balanced: keep group loads within ``[floor(T / g), ceil(T / g)]``
            (unit inflows only).
        feeders_lb: minimum number of feeders, over all roots. A subtree has
            one feeder and a ring two, so with rings an odd ``feeders_lb`` is
            rounded up.
        feeders_ub: maximum number of feeders, over all roots (unlimited if
            ``None``); with rings, an odd one is rounded down.
        root_feeders_lb: (R,) minimum number of feeders of each root.
        root_feeders_ub: (R,) maximum number of feeders of each root; ``None``
            entries are unlimited. A subtree has one feeder and a ring two.
        root_capacity: (R,) maximum total inflow of each root; ``None`` entries
            are unlimited. With unit inflows, a ring between two roots may open
            anywhere that keeps each arm within ``capacity``.
        initial_solutions: solutions to seed the search with, each a list of
            groups as lists of terminals.
        initial_linkbits: solutions to seed the search with, each packed
            big-endian ``linkbits`` bytes of length ``ceil((E + T) / 8)``.
        allow_infeasible_initial: accept infeasible initial solutions (rejected
            with ``ValueError`` otherwise).
        verbose: write the search progress to the log.
        log_callback: callable receiving each log line.
        **algorithm_parameters: search parameters (see
            :data:`DEFAULT_ALGO_PARAMS`), e.g. ``seed``, ``time_limit``,
            ``nb_iter``, ``num_threads`` and ``pool_size``.

    Returns:
        The best solution found and the pool.

    Raises:
        ValueError: the problem is malformed or its bounds cannot be met, or an
            initial solution is malformed or infeasible.
    """
    problem = prepare_problem(
        VertexC,
        d2root,
        links,
        link_length,
        capacity=capacity,
        topology=topology,
        inflow=inflow,
        blockage_targets=blockage_targets,
        blockage_coords=blockage_coords,
        crossing_pairs=crossing_pairs,
        crossing_triples=crossing_triples,
        balanced=balanced,
        feeders_lb=feeders_lb,
        feeders_ub=feeders_ub,
        root_feeders_lb=root_feeders_lb,
        root_feeders_ub=root_feeders_ub,
        root_capacity=root_capacity,
    )
    return solve_prepared(
        problem,
        initial_solutions=initial_solutions,
        initial_linkbits=initial_linkbits,
        allow_infeasible_initial=allow_infeasible_initial,
        verbose=verbose,
        log_callback=log_callback,
        **algorithm_parameters,
    )


def prepare_problem(
    VertexC,
    d2root,
    links,
    link_length,
    *,
    capacity,
    topology='radial',
    inflow=None,
    blockage_targets=None,
    blockage_coords=None,
    crossing_pairs=None,
    crossing_triples=None,
    balanced=False,
    feeders_lb=0,
    feeders_ub=None,
    root_feeders_lb=None,
    root_feeders_ub=None,
    root_capacity=None,
):
    """Prepare immutable native problem data for repeated or concurrent solves."""
    if topology not in ('radial', 'ringed'):
        raise ValueError(f"topology must be 'radial' or 'ringed', got {topology!r}")
    VertexC = np.ascontiguousarray(VertexC, dtype=np.float64)
    d2root_arr = np.ascontiguousarray(d2root, dtype=np.float64)
    if d2root_arr.ndim == 1:
        nb_roots = 1
        d2root_flat = d2root_arr
    elif d2root_arr.ndim == 2:
        nb_roots = int(d2root_arr.shape[1])
        d2root_flat = d2root_arr.reshape(-1)
    else:
        raise ValueError(
            f'd2root must be 1D (T,) or 2D (T, R), got shape {d2root_arr.shape}'
        )
    links = np.ascontiguousarray(links, dtype=np.int64).reshape(-1, 2)
    link_length = np.ascontiguousarray(link_length, dtype=np.float64)
    targets_flat, coords_arr = _blockage_target_args(
        blockage_targets, blockage_coords, d2root_arr.shape[0], nb_roots
    )
    inflow = (
        np.zeros(0, dtype=np.int64)
        if inflow is None
        else np.ascontiguousarray(inflow, dtype=np.int64)
    )
    pairs = (
        np.zeros((0, 2), dtype=np.int64)
        if crossing_pairs is None
        else np.ascontiguousarray(crossing_pairs, dtype=np.int64).reshape(-1, 2)
    )
    triples = (
        np.zeros((0, 3), dtype=np.int64)
        if crossing_triples is None
        else np.ascontiguousarray(crossing_triples, dtype=np.int64).reshape(-1, 3)
    )
    root_lb = (
        np.zeros(0, dtype=np.int64)
        if root_feeders_lb is None
        else np.ascontiguousarray(root_feeders_lb, dtype=np.int64)
    )
    root_ub = (
        np.zeros(0, dtype=np.int64)
        if root_feeders_ub is None
        else np.ascontiguousarray(
            [-1 if v is None else v for v in root_feeders_ub], dtype=np.int64
        )
    )
    root_cap = (
        np.zeros(0, dtype=np.int64)
        if root_capacity is None
        else np.ascontiguousarray(
            [-1 if v is None else v for v in root_capacity], dtype=np.int64
        )
    )
    return _core.prepare(
        VertexC,
        d2root_flat,
        nb_roots,
        links,
        link_length,
        targets_flat,
        coords_arr,
        pairs,
        triples,
        inflow,
        topology == 'ringed',
        capacity,
        bool(balanced),
        feeders_lb,
        -1 if feeders_ub is None else feeders_ub,
        root_lb,
        root_ub,
        root_cap,
    )


def solve_prepared(
    problem,
    *,
    initial_solutions=None,
    initial_linkbits=None,
    allow_infeasible_initial=False,
    verbose=False,
    log_callback=None,
    **algorithm_parameters,
):
    """Start an independent search over data returned by prepare_problem()."""
    initial_solutions = (
        []
        if initial_solutions is None
        else [
            [[int(t) for t in group] for group in solution]
            for solution in initial_solutions
        ]
    )
    initial_linkbits = (
        []
        if initial_linkbits is None
        else [bytes(bits) for bits in initial_linkbits]
    )
    result = _core.solve(
        problem,
        **_algorithm_args(algorithm_parameters),
        verbose=verbose,
        log_callback=log_callback,
        initial_solutions=initial_solutions,
        initial_linkbits=initial_linkbits,
        allow_infeasible_initial=allow_infeasible_initial,
    )
    return Solution(result)
