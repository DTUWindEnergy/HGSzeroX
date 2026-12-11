"""Python interface of HGSzeroX for capacitated, non-crossing network routing.

HGSzeroX is a Hybrid Genetic Search with zero crossings (zeroX): unlike HGS-CVRP,
from which it derives, its networks are crossing-free.

A problem has ``R`` roots and ``T`` terminals, numbered from 0. A solution
partitions the terminals into groups: radial subtrees (paths from a root) or
rings (paths from a root to a root). Each group is an ordered sequence of
terminals joined by links and connected to roots by feeders: a subtree by one
feeder, at the end listed first; a ring by one feeder at each end (twice the
same one for a ring of a single terminal at a single root). The two ends of a
ring may be fed by different roots, the link between those roots being
implicit (it is not in ``links`` and adds no length), unless ``root_capacity``
is given with unequal ``inflow``.

Crossings between links are given as OptiWindNet models them: a link of the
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
    'PoolEntry',
    'Solution',
    'link_blockmap',
    'solve',
)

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

    Attributes:
        length: total length of the links and feeders of ``groups``.
        blockage: per-root tuple of length ``R`` counting, for each root ``r``,
            how many terminals connected to ``r`` are blocked by the active links
            of ``groups``.
        linkbits: packed big-endian bits of the links and feeders used: ``E``
            terminal-link bits, in the order of ``links``, then ``T * R`` feeder
            bits, terminal-major (bit ``E + t * R + r`` for the feeder of
            terminal ``t`` to root ``r``), padded with zeros to whole bytes;
            ``None`` when the solution is not search-feasible.
        groups: groups as lists of terminals, each starting from a fed terminal.
        group_roots: roots of each group in ``groups``: a 0-based root index
            per radial subtree; for rings, a pair ``(first, last)`` of the
            roots of the feeders of the group's first and last terminals, like
            OptiWindNet's ``(open_root, walk, close_root)`` ring routes.
        ring_splits: number of terminals on the first arm of each ring,
            matching the orientation of ``groups`` (empty for radial
            subtrees): where the ring's arm loads balance best, except that
            under ``root_capacity`` rings between two roots open where needed
            to meet it. Of two equally balanced open points, a ring between
            two roots leaves the larger arm on the lower-index root, and a
            ring at a single root opens at the longer link, as OptiWindNet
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
        """Packed big-endian linkbits (E link bits + T * R feeder bits), or None."""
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
        """Root of each subtree, or ``(first, last)`` roots of each ring, in ``groups``."""
        self._decode()
        return self._group_roots

    @property
    def ring_splits(self) -> list[int]:
        """Number of terminals on the first arm of each ring (see the class docstring)."""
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


class Solution:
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
        length: total length of the links and feeders of ``groups``.
        blockage: per-root tuple of length ``R`` counting, for each root ``r``,
            how many terminals connected to ``r`` are blocked by the active links
            of ``groups``.
        linkbits: packed big-endian links and feeders of the best candidate (see
            :class:`PoolEntry`), or ``None`` when it is not search-feasible.
        feasible: whether ``groups`` is feasible; if not, the following count
            its violations.
        n_crossings: number of crossings between the links used: the
            ``crossing_pairs`` with both links used, plus ``u * (u - 1) / 2``
            for each of the ``crossing_triples`` with ``u`` links used.
        n_unavailable: number of consecutive terminals of a group that are not
            an available (finite-length) pair of ``links``, plus the feeders
            used of infinite length.
        load_violation: load outside the group bounds (``capacity``, or the
            ``balanced`` range), plus a ring's arm load in excess of
            ``capacity``, summed over the groups.
        feeders_shortfall: number of feeders missing to reach ``feeders_lb``.
        root_feeders_violation: number of feeders by which the per-root
            feeder counts miss ``root_feeders_lb`` or exceed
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
            ``'no_improvement'`` (stagnated for ``nb_iter_no_improvement``
            iterations after ``max_restarts`` population restarts).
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
        self.discovery_restart = result.discovery_restart
        self.discovery_iter = result.discovery_iter
        self.n_restarts = result.n_restarts
        self.iterations = result.iterations
        self.termination = result.termination
        self.time = result.time
        self.tuning = result.tuning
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
            f'pool={len(self.pool)}, iterations={self.iterations}, '
            f'n_restarts={self.n_restarts})'
        )


def _blockage_target_args(blockage_targets, blockage_coords, nb_terminals, nb_roots):
    """Validate and normalize optional blockage target/coordinate arrays."""
    if blockage_targets is None:
        targets_flat = np.zeros(0, dtype=np.int32)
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
        targets_flat = np.ascontiguousarray(arr, dtype=np.int32).reshape(-1)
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
    """Compute geometric line-of-sight blockage bitmaps for terminal links.

    For each link ``(u, v)`` in ``links`` and each root ``r`` in ``0..R-1``,
    terminal ``t`` is marked blocked if segment ``(u, v)`` crosses the line of
    sight from root ``r`` to ``target(t, r)``. By default ``target(t, r)`` is
    terminal ``t`` itself; ``blockage_targets`` and ``blockage_coords`` may
    override individual ``(t, r)`` pairs (e.g. ``-1`` to exclude, or a bend
    vertex stand-in for obstructed feeders).

    Args:
        VertexC: (T + R, 2) coordinates of the ``T`` terminals followed by the
            ``R`` roots.
        links: (E, 2) terminal links, as pairs of terminal indices.
        nb_roots: number of roots ``R`` at the end of ``VertexC``.
        blockage_targets: optional integer array of shape ``(T, R)`` (or
            ``(T,)`` when ``R == 1``) giving the blockage target for each
            ``(t, r)``: ``-1`` excludes ``(t, r)``, ``0 <= id < T`` uses
            ``VertexC[id]``, and ``T <= id < T + M`` uses
            ``blockage_coords[id - T]``.
        blockage_coords: optional ``(M, 2)`` coordinates of extra blockage
            target points referenced by ``blockage_targets``.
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
    VertexC_arr = np.ascontiguousarray(VertexC, dtype=np.float64)
    if VertexC_arr.ndim != 2 or VertexC_arr.shape[1] != 2:
        raise ValueError(
            f'VertexC must have shape (T + R, 2), got {VertexC_arr.shape}'
        )
    R = int(nb_roots)
    T = int(VertexC_arr.shape[0]) - R
    links_arr = np.ascontiguousarray(links, dtype=np.int32)
    if links_arr.size == 0:
        links_arr = links_arr.reshape(0, 2)
    elif links_arr.ndim != 2 or links_arr.shape[1] != 2:
        raise ValueError(f'links must have shape (E, 2), got {links_arr.shape}')
    targets_flat, coords_arr = _blockage_target_args(
        blockage_targets, blockage_coords, T, R
    )
    bm_u8 = _core.link_blockmap(VertexC_arr, R, links_arr, targets_flat, coords_arr)
    if packed:
        return bm_u8
    return np.unpackbits(bm_u8, axis=-1, bitorder='big')[..., :T].astype(np.bool_)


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
    """Find a short network of groups connecting the terminals to the roots.

    Only the finite links and the finite feeders may be used, no two links of a
    crossing pair or triple may both be used, and the feeder counts and the loads must be
    within the bounds: the search penalizes solutions that break these rules
    and never returns one as feasible.

    Args:
        VertexC: (T + R, 2) coordinates of the terminals followed by the ``R``
            roots.
        d2root: (T,) feeder length of each terminal to the single root, or
            (T, R) to each of the ``R`` roots; ``inf`` where the terminal cannot
            have a feeder to that root.
        links: (E, 2) terminal links, as pairs of terminals (in linkbits order).
        link_length: (E,) length of each link; ``inf`` where the link cannot be
            used.
        capacity: maximum load of a radial subtree, or of each arm of a ring
            (a ring holds up to ``2 * capacity`` total load).
        topology: ``'radial'`` (subtrees) or ``'ringed'`` (rings).
        inflow: (T,) integer inflow of each terminal (one each if ``None``).
        blockage_targets: optional integer array of shape ``(T, R)`` (or
            ``(T,)`` when ``R == 1``) overriding the geometric blockage target
            of each ``(t, r)``: ``-1`` excludes ``(t, r)``, ``0 <= id < T``
            uses ``VertexC[id]``, and ``T <= id < T + M`` uses
            ``blockage_coords[id - T]``.
        blockage_coords: optional ``(M, 2)`` coordinates of extra blockage
            target points referenced by ``blockage_targets``.
        crossing_pairs: (P, 2) links that cross, each link in at most one
            pair: a Delaunay link and the diagonal of the quadrilateral around
            it.
        crossing_triples: (Q, 3) links that cross pairwise, ``-1`` for a
            missing member, each link in at most two triples: the diagonals
            across the sides of a triangle. No two links may cross in more
            than one pair or triple.
        balanced: keep the loads of the ``g`` groups within
            ``[floor(T / g), ceil(T / g)]`` (unit inflows only).
        feeders_lb: minimum number of feeders, over all roots. A subtree has
            one feeder and a ring two, so with rings an odd ``feeders_lb`` is
            rounded up.
        feeders_ub: maximum number of feeders, over all roots (unlimited if
            ``None``); with rings, an odd one is rounded down. The sums of
            ``root_feeders_lb`` and ``root_feeders_ub`` bound these feeders
            too.
        root_feeders_lb: (R,) minimum number of feeders of each root.
        root_feeders_ub: (R,) maximum number of feeders of each root; ``None``
            entries are unlimited. A subtree has one feeder, and a ring two at
            its root or, between two roots, one at each. Where rings stay at
            a single root (see ``root_capacity``), each root's feeders are
            even in number, so its odd bounds round as ``feeders_lb`` and
            ``feeders_ub`` do.
        root_capacity: (R,) maximum total load of each root; ``None`` entries
            are unlimited. A ring between two roots may open anywhere that
            keeps each arm within ``capacity``, so its load is shared between
            them as the capacities require. With unequal ``inflow``, root
            capacities keep each ring at a single root.
        initial_solutions: initial solutions as sequences of groups (each a
            sequence of terminal indices) or ``(groups, group_roots)`` pairs.
        initial_linkbits: initial solutions as packed big-endian ``linkbits``
            (see :class:`PoolEntry`) of length ``ceil((E + T * R) / 8)``.
        allow_infeasible_initial: if ``False`` (default), reject infeasible
            initial solutions with ``ValueError``; if ``True``, admit them into
            the infeasible subpopulation.
        verbose: write the search progress to the log.
        log_callback: callable receiving each log line.
        **algorithm_parameters: search parameters (see
            :data:`DEFAULT_ALGO_PARAMS`), e.g. ``seed``, ``time_limit``,
            ``max_iter``, ``nb_iter_no_improvement``, ``min_rel_improvement``,
            ``max_restarts``, ``num_threads``, ``pool_size``, ``pool_max_dominators``
            and ``autotune``.

            ``pool_max_dominators`` (default ``2``) is the maximum number of
            other pool entries that may dominate a solution in length and
            per-root blockage. ``0`` keeps only undominated solutions.

            ``autotune`` (default ``True``) sizes the population for the
            budget: once the first 24 initial individuals are built, it
            estimates the iterations that ``time_limit`` and ``max_iter``
            leave, and for few of them halves ``mu`` and ``lambda_`` and starts
            from fewer individuals (see ``Solution.tuning``). ``False`` keeps
            ``mu``, ``lambda_`` and ``4 * mu`` initial individuals.

            Stopping and restarts: the search stops as soon as any active limit
            is reached — ``time_limit > 0`` (seconds of active solve time: CPU
            time plus the time the solver's threads wait for each other, so a
            run takes about ``time_limit`` of wall-clock time on an idle
            machine, and longer under load),
            ``max_iter > 0`` (total iterations across restarts), or stagnation
            (``nb_iter_no_improvement`` consecutive iterations without a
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
        ValueError: the problem is malformed or its bounds cannot be met, an
            initial solution is invalid, or a search parameter is invalid.
    """
    problem = _problem_args(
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
    algorithm = _algorithm_args(algorithm_parameters)
    init_groups = (
        []
        if initial_solutions is None
        else [[[int(t) for t in g] for g in sol] for sol in initial_solutions]
    )
    initial_linkbits = (
        []
        if initial_linkbits is None
        else [bytes(bits) for bits in initial_linkbits]
    )
    result = _core.solve(
        **problem,
        **algorithm,
        verbose=verbose,
        log_callback=log_callback,
        initial_solutions=init_groups,
        initial_linkbits=initial_linkbits,
        allow_infeasible_initial=allow_infeasible_initial,
    )
    return Solution(result)


def _problem_args(
    VertexC,
    d2root,
    links,
    link_length,
    *,
    capacity,
    topology,
    inflow,
    blockage_targets,
    blockage_coords,
    crossing_pairs,
    crossing_triples,
    balanced,
    feeders_lb,
    feeders_ub,
    root_feeders_lb,
    root_feeders_ub,
    root_capacity,
):
    """Return the problem arguments of the native solve, as contiguous arrays."""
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
    links = np.ascontiguousarray(links, dtype=np.int32).reshape(-1, 2)
    link_length = np.ascontiguousarray(link_length, dtype=np.float64)
    nb_terminals = int(d2root_arr.shape[0])
    targets_flat, coords_arr = _blockage_target_args(
        blockage_targets, blockage_coords, nb_terminals, nb_roots
    )
    inflow = (
        np.zeros(0, dtype=np.int32)
        if inflow is None
        else np.ascontiguousarray(inflow, dtype=np.int32)
    )
    pairs = (
        np.zeros((0, 2), dtype=np.int32)
        if crossing_pairs is None
        else np.ascontiguousarray(crossing_pairs, dtype=np.int32).reshape(-1, 2)
    )
    triples = (
        np.zeros((0, 3), dtype=np.int32)
        if crossing_triples is None
        else np.ascontiguousarray(crossing_triples, dtype=np.int32).reshape(-1, 3)
    )
    root_lb = (
        np.zeros(0, dtype=np.int32)
        if root_feeders_lb is None
        else np.ascontiguousarray(root_feeders_lb, dtype=np.int32)
    )
    root_ub = (
        np.zeros(0, dtype=np.int32)
        if root_feeders_ub is None
        else np.ascontiguousarray(
            [-1 if v is None else v for v in root_feeders_ub], dtype=np.int32
        )
    )
    root_cap = (
        np.zeros(0, dtype=np.int32)
        if root_capacity is None
        else np.ascontiguousarray(
            [-1 if v is None else v for v in root_capacity], dtype=np.int32
        )
    )
    return {
        'VertexC': VertexC,
        'd2root': d2root_flat,
        'nb_roots': nb_roots,
        'links': links,
        'link_length': link_length,
        'blockage_targets': targets_flat,
        'blockage_coords': coords_arr,
        'crossing_pairs': pairs,
        'crossing_triples': triples,
        'inflow': inflow,
        'ringed': topology == 'ringed',
        'capacity': capacity,
        'balanced': bool(balanced),
        'feeders_lb': feeders_lb,
        'feeders_ub': -1 if feeders_ub is None else feeders_ub,
        'root_feeders_lb': root_lb,
        'root_feeders_ub': root_ub,
        'root_capacity': root_cap,
    }
