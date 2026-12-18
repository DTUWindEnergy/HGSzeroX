# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Python interface of HGSzeroX, enabling crossing-free routing of capacitated networks.

HGSzeroX is a Hybrid Genetic Search with zero crossings (zeroX): unlike HGS-CVRP,
from which it derives, it enables crossing-free network routing, as no two
inter-terminal links of its solutions cross.

A problem has ``R`` roots and ``T`` terminals, numbered from 0. A solution
partitions the terminals into groups: radial subtrees (paths from a root) or
rings (paths from a root to a root). Each group is an ordered sequence of
terminals joined by inter-terminal links and connected to roots by feeder
links: a subtree by one feeder link, at the end listed first; a ring by one
feeder link at each end (twice the same one for a ring of a single terminal at
a single root). The two ends of a ring may be fed by different roots, the link
between those roots being implicit (it is not in ``links`` and adds no
length), unless ``root_capacity``
is given with unequal ``inflow``.

Crossings between inter-terminal links are given as OptiWindNet models them:
a link of the
Delaunay triangulation crosses only the diagonal of the quadrilateral around it
(``crossing_pairs``), and the diagonals across the sides of a triangle cross
each other inside it (``crossing_triples``). A solution may use at most one
link of a pair or triple, and counts a crossing for each two links it uses of
one.
"""

from collections.abc import Sequence
from typing import overload

import numpy as np

from . import _core

__all__ = (
    'DEFAULT_ALGO_PARAMS',
    'InitialSolutionError',
    'PoolEntry',
    'Solution',
    'link_blockmap',
    'solve',
)

InitialSolutionError = _core.InitialSolutionError
InitialSolutionError.__doc__ = (
    'An initial solution is malformed or infeasible (a :class:`ValueError`).\n\n'
    'Its message starts by naming the rejected initial solution and a colon,\n'
    'e.g. ``initial_linkbits[0]:``.'
)

DEFAULT_ALGO_PARAMS = _core.default_algorithm_parameters()
"""Default algorithm parameters, by the names accepted by :func:`solve`."""


def _algorithm_args(overrides):
    unknown = set(overrides) - set(DEFAULT_ALGO_PARAMS)
    if unknown:
        raise TypeError(f'Unknown algorithm parameters: {sorted(unknown)}')
    return {
        key: type(DEFAULT_ALGO_PARAMS[key])(value) for key, value in overrides.items()
    }


_UNSET = object()


class PoolEntry:
    """A solution of the pool (or the best solution), detached from the solver.

    Attributes:
        length: total length of the inter-terminal and feeder links of
            ``groups``.
        blockage: per-root tuple of length ``R`` counting, for each root ``r``,
            the obstructions by the active inter-terminal links of ``groups``:
            each pair of such a link and a terminal incident on a feeder link
            to ``r`` whose target-to-``r`` line the link crosses (a feeder
            link crossed by two links counts twice).
        linkbits: packed big-endian bits of the inter-terminal and feeder links
            used: ``E`` inter-terminal link bits, in the order of ``links``,
            then ``T * R`` feeder link bits, terminal-major (bit
            ``E + t * R + r`` for the feeder link of terminal ``t`` to root
            ``r``), padded with zeros to whole bytes;
            ``None`` when the solution is not search-feasible.
        groups: groups as lists of terminals, each starting from a fed terminal.
        group_roots: roots of each group in ``groups``: a 0-based root index
            per radial subtree; for rings, a pair ``(first, last)`` of the
            roots of the feeder links of the group's first and last terminals,
            like
            OptiWindNet's ``(open_root, walk, close_root)`` ring routes.
        ring_splits: number of terminals on the first arm of each ring,
            matching the orientation of ``groups`` (empty for radial
            subtrees): where the ring's arm loads balance best, except that
            under ``root_capacity`` rings between two roots open where needed
            to meet it. Of two equally balanced open points, a ring between
            two roots leaves the larger arm on the lower-index root, and a
            ring at a single root opens at the longer inter-terminal link, as
            OptiWindNet
            does.

    ``linkbits``, ``groups``, ``group_roots`` and ``ring_splits`` are
    materialised lazily on first access and cached, so reading only ``length``,
    ``blockage`` or ``linkbits`` never decodes ``groups``.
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
        self.blockage = tuple(entry.blockage)
        self._entry = entry
        self._linkbits = _UNSET
        self._groups = _UNSET
        self._group_roots = _UNSET
        self._ring_splits = _UNSET

    @property
    def linkbits(self) -> bytes | None:
        """Packed big-endian inter-terminal and feeder link bits, or None."""
        if self._linkbits is _UNSET:
            self._linkbits = self._entry.linkbits
        return self._linkbits

    def _decode(self):
        if self._groups is _UNSET:
            groups, group_roots, ring_splits = self._entry.decode()
            self._ring_splits = ring_splits
            self._group_roots = group_roots
            self._groups = groups

    @property
    def groups(self) -> list[list[int]]:
        """Groups as lists of terminals, each starting from a fed terminal."""
        self._decode()
        return self._groups

    @property
    def group_roots(self) -> list[int] | list[tuple[int, int]]:
        """Root of each subtree, or ``(first, last)`` of each ring, in ``groups``."""
        self._decode()
        return self._group_roots

    @property
    def ring_splits(self) -> list[int]:
        """Number of terminals on the first arm of each ring (see the class)."""
        self._decode()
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


class Solution(PoolEntry):
    """Outcome of :func:`solve`.

    The best candidate is the shortest feasible solution or, failing one, the
    candidate with fewest crossings among those satisfying all other bounds,
    then the best remaining infeasible candidate.

    Attributes:
        groups: groups of the best candidate (see :class:`PoolEntry`), decoded
            lazily from ``linkbits`` when available.
        group_roots: roots of each group in ``groups`` (see
            :class:`PoolEntry`).
        ring_splits: number of terminals on the first arm of each ring (see
            :class:`PoolEntry`).
        length: total length of the inter-terminal and feeder links of
            ``groups``.
        blockage: per-root tuple of length ``R`` counting, for each root ``r``,
            the obstructions by the active inter-terminal links of ``groups``:
            each pair of such a link and a terminal incident on a feeder link
            to ``r`` whose target-to-``r`` line the link crosses (a feeder
            link crossed by two links counts twice).
        linkbits: packed big-endian inter-terminal and feeder links of the best
            candidate (see
            :class:`PoolEntry`), or ``None`` when it is not search-feasible.
        feasible: whether ``groups`` is feasible; if not, the following count
            its violations.
        n_crossings: number of crossings between the inter-terminal links
            used: the
            ``crossing_pairs`` with both links used, plus ``u * (u - 1) / 2``
            for each of the ``crossing_triples`` with ``u`` links used.
        n_unavailable: number of consecutive terminals of a group that are not
            an available inter-terminal link (a pair of ``links`` not in
            ``unavailable``), plus the feeder links used that are in
            ``unavailable``.
        load_violation: load outside the group bounds (``capacity``, or the
            ``balanced`` range), plus a ring's arm load in excess of
            ``capacity``, summed over the groups.
        feeders_shortfall: number of feeder links missing to reach
            ``feeders_lb``.
        root_feeders_violation: number of feeder links by which the per-root
            feeder link counts miss ``root_feeders_lb`` or exceed
            ``root_feeders_ub``, summed over the roots.
        root_load_violation: total load in excess of ``root_capacity``, summed
            over the roots.
        pool: feasible solutions that few others dominate in
            ``(length, *blockage)``, shortest first (the first one being
            ``groups`` when feasible), up to ``pool_size``.
        time: [s] active solve time of the run, which ``time_limit`` bounds:
            the CPU time of its threads plus the time they wait for each
            other, averaged over them; equal to wall-clock time on an idle
            machine, less under load.
        tuning: population size chosen by ``autotune``: ``'short'``,
            ``'medium'`` or ``'long'`` for budgets of few to many iterations,
            or ``'off'``.
        tuning_iterations: number of iterations ``autotune`` expected the
            budget to allow when it chose ``tuning``: ``inf`` without a
            ``time_limit`` or ``max_iter``, ``nan`` when ``tuning`` is
            ``'off'``.
        discovery_time: [s] active solve time when the best candidate was
            recorded.
        discovery_restart: number of population restarts performed when the
            best candidate was recorded (``n_restarts`` if it was found after
            the last one).
        discovery_iter: iterations of restart ``discovery_restart`` performed
            when the best candidate was recorded, counting the one in progress;
            0 if it came from building that restart's population, or from the
            initial solutions.
        n_restarts: number of population restarts performed.
        iterations: number of iterations performed, across all restarts.
        termination: stopping reason — ``'singleton'`` (single terminal),
            ``'time_limit'`` (``time`` reached ``time_limit``),
            ``'iteration_limit'`` (total iterations reached ``max_iter``), or
            ``'no_improvement'`` (stagnated for ``n_iter_no_improvement``
            iterations after ``max_restarts`` population restarts).
        log: solver log.
    """

    def __init__(self, result):
        super().__init__(result.best)
        self.feasible = result.feasible
        self.n_crossings = result.n_crossings
        self.n_unavailable = result.n_unavailable
        self.load_violation = result.load_violation
        self.feeders_shortfall = result.feeders_shortfall
        self.root_feeders_violation = result.root_feeders_violation
        self.root_load_violation = result.root_load_violation
        self.discovery_time = result.discovery_time
        self.discovery_restart = result.discovery_restart
        self.discovery_iter = result.discovery_iter
        self.n_restarts = result.n_restarts
        self.iterations = result.iterations
        self.termination = result.termination
        self.time = result.time
        self.tuning = result.tuning
        self.tuning_iterations = result.tuning_iterations
        self.log = result.log
        self.pool = _Pool(result.n_pool, result.pool_member)

    def __repr__(self):
        return (
            f'Solution(length={self.length}, feasible={self.feasible}, '
            f'pool={len(self.pool)}, iterations={self.iterations}, '
            f'n_restarts={self.n_restarts})'
        )


def _as_2d_array(values, dtype, name, shape_label, *, allow_empty=False):
    arr = np.ascontiguousarray(values, dtype=dtype)
    if allow_empty and arr.size == 0:
        return arr.reshape(0, 2)
    if arr.ndim != 2 or arr.shape[1] != 2:
        raise ValueError(f'{name} must have shape {shape_label}, got {arr.shape}')
    return arr


def _opt_int32(values, *, cols=None, none_as_neg1=False):
    if values is None:
        return np.zeros((0, cols) if cols else 0, dtype=np.int32)
    if none_as_neg1:
        values = [-1 if v is None else v for v in values]
    arr = np.ascontiguousarray(values, dtype=np.int32)
    return arr.reshape(-1, cols) if cols else arr


def _blockage_targets_arg(blockage_targets, n_terminals, n_roots):
    """Validate and flatten an optional blockage target array."""
    if blockage_targets is None:
        return np.zeros(0, dtype=np.int32)
    arr = np.asarray(blockage_targets)
    if not np.issubdtype(arr.dtype, np.integer):
        raise ValueError(
            f'blockage_targets must have an integer dtype, got {arr.dtype}'
        )
    if arr.ndim == 1 and n_roots == 1:
        if arr.shape != (n_terminals,):
            raise ValueError(
                f'1D blockage_targets must have shape {(n_terminals,)}, got {arr.shape}'
            )
    elif arr.ndim == 2:
        expected = (n_terminals, n_roots)
        if arr.shape != expected:
            raise ValueError(
                f'2D blockage_targets must have shape {expected}, got {arr.shape}'
            )
    else:
        raise ValueError(
            'blockage_targets must be 2D (T, R) (or 1D (T,) when R == 1), '
            f'got shape {arr.shape}'
        )
    return np.ascontiguousarray(arr, dtype=np.int32).reshape(-1)


def link_blockmap(
    coords,
    links,
    n_roots: int = 1,
    *,
    blockage_targets=None,
    packed: bool = True,
) -> np.ndarray:
    """Compute geometric line-of-sight blockage bitmaps for inter-terminal links.

    For each inter-terminal link ``(u, v)`` in ``links`` and each root ``r`` in
    ``0..R-1``, terminal ``t`` is marked blocked if segment ``(u, v)`` crosses the line
    of sight from root ``r`` to ``target(t, r)``. By default ``target(t, r)`` is
    terminal ``t`` itself; ``blockage_targets`` may override individual ``(t, r)`` pairs
    (e.g. ``-1`` to exclude, or a bend vertex stand-in for obstructed feeder links).

    Args:
        coords: coordinates of the ``T`` terminals, then of any extra points
            that ``blockage_targets`` refers to, then of the ``R`` roots (the
            last ``R`` rows). Without ``blockage_targets``, ``T + R`` rows.
        links: (E, 2) inter-terminal links, as pairs of terminal indices.
        n_roots: number of roots ``R`` at the end of ``coords``.
        blockage_targets: optional integer array of shape ``(T, R)`` (or
            ``(T,)`` when ``R == 1``) giving the blockage target of each
            ``(t, r)``: ``-1`` excludes ``(t, r)``, otherwise a row of
            ``coords`` before the roots (a terminal or an extra point).
        packed: if ``True`` (default), return big-endian packed ``uint8`` of
            shape ``(E, R, ceil(T / 8))`` (matching
            ``numpy.packbits(..., bitorder='big')`` and
            ``bitarray(endian='big')``); if ``False``, return ``bool`` of shape
            ``(E, R, T)``.

    Returns:
        Contiguous ``uint8`` array of shape ``(E, R, ceil(T / 8))`` when
        ``packed=True``, or ``bool`` array of shape ``(E, R, T)`` when
        ``packed=False``.
    """
    coords_arr = _as_2d_array(coords, np.float64, 'coords', '(T + M + R, 2)')
    R = int(n_roots)
    T = (
        int(coords_arr.shape[0]) - R
        if blockage_targets is None
        else int(np.shape(blockage_targets)[0])
    )
    links_arr = _as_2d_array(links, np.int32, 'links', '(E, 2)', allow_empty=True)
    targets_flat = _blockage_targets_arg(blockage_targets, T, R)
    bm_u8 = _core.link_blockmap(coords_arr, T, R, links_arr, targets_flat)
    if packed:
        return bm_u8
    return np.unpackbits(bm_u8, axis=-1, bitorder='big')[..., :T].astype(np.bool_)


def solve(
    coords,
    d2root,
    links,
    link_length,
    *,
    capacity: int,
    topology: str = 'radial',
    inflow=None,
    unavailable=None,
    blockage_targets=None,
    crossing_pairs=None,
    crossing_triples=None,
    balanced: bool = False,
    feeders_lb: int = 0,
    feeders_ub: int | None = None,
    root_feeders_lb=None,
    root_feeders_ub=None,
    root_capacity=None,
    initial_linkbits=None,
    verbose: bool = False,
    log_callback=None,
    **algorithm_parameters,
) -> Solution:
    """Find a short network of groups connecting the terminals to the roots.

    Only the inter-terminal links and the feeder links not in ``unavailable``
    may be used, no two inter-terminal links of a crossing pair or triple may
    both be used, and the feeder link counts and the loads must be within the
    bounds: the search penalizes solutions that break these rules and never
    returns one as feasible.

    Args:
        coords: coordinates of the ``T`` terminals, then of any extra points
            that ``blockage_targets`` refers to, then of the ``R`` roots (the
            last ``R`` rows).
        d2root: (T,) feeder link length of each terminal to the single root, or
            (T, R) to each of the ``R`` roots.
        links: (E, 2) inter-terminal links, as pairs of terminals (in linkbits
            order).
        link_length: (E,) length of each inter-terminal link.
        capacity: maximum load of a radial subtree, or of each arm of a ring
            (a ring holds up to ``2 * capacity`` total load).
        topology: ``'radial'`` (subtrees) or ``'ringed'`` (rings).
        inflow: (T,) integer inflow of each terminal (one each if ``None``).
        unavailable: inter-terminal and feeder links that may not be used, as
            linkbits positions (see :class:`PoolEntry`): ``e`` for
            inter-terminal link ``e`` and ``E + t * R + r`` for the feeder link
            of terminal ``t`` to root ``r``.
            A solution using one is infeasible, and it is priced at its length
            in ``link_length`` or ``d2root``. All lengths must be finite and
            non-negative.
        blockage_targets: optional integer array of shape ``(T, R)`` (or
            ``(T,)`` when ``R == 1``) overriding the geometric blockage target
            of each ``(t, r)``: ``-1`` excludes ``(t, r)``, otherwise a row of
            ``coords`` before the roots (a terminal or an extra point).
        crossing_pairs: (P, 2) inter-terminal links that cross, each link in
            at most one
            pair: a Delaunay link and the diagonal of the quadrilateral around
            it.
        crossing_triples: (Q, 3) inter-terminal links that cross pairwise,
            ``-1`` for a
            missing member, each link in at most two triples: the diagonals
            across the sides of a triangle. No two links may cross in more
            than one pair or triple.
        balanced: keep the loads of the ``g`` groups within
            ``[floor(T / g), ceil(T / g)]`` (unit inflows only).
        feeders_lb: minimum number of feeder links, over all roots. A subtree
            has one feeder link and a ring two, so with rings an odd ``feeders_lb`` is
            rounded up.
        feeders_ub: maximum number of feeder links, over all roots (unlimited if
            ``None``); with rings, an odd one is rounded down. The sums of
            ``root_feeders_lb`` and ``root_feeders_ub`` bound these feeder
            links too.
        root_feeders_lb: (R,) minimum number of feeder links of each root.
        root_feeders_ub: (R,) maximum number of feeder links of each root;
            ``None`` entries are unlimited. A subtree has one feeder link, and
            a ring two at
            its root or, between two roots, one at each. Where rings stay at
            a single root (see ``root_capacity``), each root's feeder links are
            even in number, so its odd bounds round as ``feeders_lb`` and
            ``feeders_ub`` do.
        root_capacity: (R,) maximum total load of each root; ``None`` entries
            are unlimited. A ring between two roots may open anywhere that
            keeps each arm within ``capacity``, so its load is shared between
            them as the capacities require. With unequal ``inflow``, root
            capacities keep each ring at a single root.
        initial_linkbits: initial solutions of the search, each packed
            big-endian ``linkbits`` (see :class:`PoolEntry`) of length
            ``ceil((E + T * R) / 8)``. Solutions must satisfy all load, feeder
            link, root, and crossing constraints; unavailable inter-terminal or
            feeder links are
            accepted into the infeasible subpopulation and
            immediately repaired before the search starts.
        verbose: write the search progress to the log.
        log_callback: callable receiving each log line.
        **algorithm_parameters: search parameters (see
            :data:`DEFAULT_ALGO_PARAMS`), e.g. ``seed``, ``time_limit``,
            ``max_iter``, ``n_iter_no_improvement``, ``min_rel_improvement``,
            ``max_restarts``, ``n_threads``, ``pool_size``, ``pool_max_dominators``
            and ``autotune``.

            ``pool_max_dominators`` (default ``3``) is the maximum number of
            other pool entries that may dominate a solution in length and
            per-root blockage. ``0`` keeps only undominated solutions.

            ``subpop_size`` (default ``45``) is the number of members of each
            subpopulation (feasible and infeasible): every insertion beyond
            that removes the worst member by biased fitness among those past
            their ``grace_period`` (default ``20``), the number of insertions
            into its subpopulation during which a new member is not removed.
            HGS-CVRP's ``mu`` and ``lambda`` correspond to ``subpop_size -
            grace_period`` and ``2 * grace_period``. Both apply only with
            ``autotune=False``.

            ``autotune`` (default ``True``) sizes the population for the
            budget, and ignores ``subpop_size`` and ``grace_period``: its
            levels were calibrated with subpopulations of 45 and a grace
            period of 20, which it starts from. Once the first 22 initial
            individuals are built, it estimates the iterations that
            ``time_limit`` and ``max_iter`` leave and picks a level
            (``Solution.tuning``, with the iterations it expected in
            ``Solution.tuning_iterations``): ``'long'`` keeps 45 and 20 and
            starts from 90 individuals, ``'medium'`` starts from 45, and
            ``'short'``, below about 1,000 iterations, halves both to 22 and
            10 and starts from 22. ``False`` uses ``subpop_size``,
            ``grace_period`` and ``2 * subpop_size`` initial individuals.

            Stopping and restarts: the search stops as soon as any active limit
            is reached — ``time_limit > 0`` (seconds of active solve time: CPU
            time plus the time the solver's threads wait for each other, so a
            run takes about ``time_limit`` of wall-clock time on an idle
            machine, and longer under load),
            ``max_iter > 0`` (total iterations across restarts), or stagnation
            (``n_iter_no_improvement`` consecutive iterations without a
            relative cost improvement of at least ``min_rel_improvement``) once
            ``max_restarts`` restarts have already been performed. When
            stagnation occurs before ``max_restarts`` is reached (or whenever
            ``max_restarts == -1``, the default), the population is restarted
            and the no-improvement counter resets. At least one stopping
            criterion must be active (``time_limit > 0``, ``max_iter > 0``, or
            ``max_restarts >= 0``), otherwise ``ValueError`` is raised.

    Returns:
        The best solution found and the pool.

    Raises:
        InitialSolutionError: an entry of ``initial_linkbits`` is malformed or
            infeasible.
        ValueError: the problem is malformed or its bounds cannot be met, or a
            search parameter is invalid.
    """
    if topology not in ('radial', 'ringed'):
        raise ValueError(f"topology must be 'radial' or 'ringed', got {topology!r}")
    coords_arr = _as_2d_array(coords, np.float64, 'coords', '(T + M + R, 2)')
    d2root_arr = np.ascontiguousarray(d2root, dtype=np.float64)
    if d2root_arr.ndim == 1:
        n_roots = 1
        d2root_flat = d2root_arr
    elif d2root_arr.ndim == 2:
        n_roots = int(d2root_arr.shape[1])
        d2root_flat = d2root_arr.reshape(-1)
    else:
        raise ValueError(
            f'd2root must be 1D (T,) or 2D (T, R), got shape {d2root_arr.shape}'
        )
    targets_flat = _blockage_targets_arg(
        blockage_targets, int(d2root_arr.shape[0]), n_roots
    )
    algorithm = _algorithm_args(algorithm_parameters)
    initial_linkbits = (
        [] if initial_linkbits is None else [bytes(bits) for bits in initial_linkbits]
    )
    result = _core.solve(
        coords=coords_arr,
        d2root=d2root_flat,
        n_roots=n_roots,
        links=np.ascontiguousarray(links, dtype=np.int32).reshape(-1, 2),
        link_length=np.ascontiguousarray(link_length, dtype=np.float64),
        unavailable=_opt_int32(unavailable),
        blockage_targets=targets_flat,
        crossing_pairs=_opt_int32(crossing_pairs, cols=2),
        crossing_triples=_opt_int32(crossing_triples, cols=3),
        inflow=_opt_int32(inflow),
        ringed=topology == 'ringed',
        capacity=capacity,
        balanced=bool(balanced),
        feeders_lb=feeders_lb,
        feeders_ub=-1 if feeders_ub is None else feeders_ub,
        root_feeders_lb=_opt_int32(root_feeders_lb),
        root_feeders_ub=_opt_int32(root_feeders_ub, none_as_neg1=True),
        root_capacity=_opt_int32(root_capacity, none_as_neg1=True),
        algorithm_parameters=algorithm,
        verbose=verbose,
        log_callback=log_callback,
        initial_linkbits=initial_linkbits,
    )
    return Solution(result)
