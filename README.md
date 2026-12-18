# HGSzeroX

**Hybrid Genetic Search enabling crossing-free routing of capacitated collection and distribution networks**
<!-- docs-intro-start -->

`HGSzeroX` (`hgszerox`) solves single- and multi-root network design problems where `T` terminals (numbered from `0`) are partitioned into radial subtrees (paths from a root) or rings (paths from a root to a root). Each group is an ordered sequence of terminals joined by inter-terminal links and connected to roots by feeder links: a subtree by one feeder link, at the end listed first; a ring by one feeder link at each end. The feeder links of a ring may go to two different roots, the link between those roots being implicit (it is not one of the given inter-terminal links and adds no length), unless root capacities are given with unequal inflows.

Only the given inter-terminal links and the feeder links not listed as `unavailable` may be used, no two inter-terminal links of a crossing pair or triple may both be used, and the feeder link counts and the loads must stay within the given bounds. The search penalizes solutions that break these rules and never returns one as feasible.

Besides the best solution, `solve()` returns a pool of the solutions that few others dominate in length and per-root blockage (for each root, the obstructions by the active inter-terminal links: each pair of such a link and a terminal incident on a feeder link to that root whose target-to-root line the link crosses, so a feeder link crossed by two links counts twice).

`HGSzeroX` was developed as the cable routing solver of [OptiWindNet](https://optiwindnet.readthedocs.io), which designs the collection networks of wind farms. It does not depend on OptiWindNet (`solve()` takes the problem as plain arrays, from Python or C++), but it settles only part of a cable layout. No two inter-terminal links of its solutions cross. Feeder links, however, are straight lines to the roots that inter-terminal links may cross: HGSzeroX does not route feeder links around such obstructions, but counts them as blockage and returns a pool of solutions that trade length for blockage. OptiWindNet completes the layout: it builds the arrays from a site (the available inter-terminal and feeder links, the crossings and the blockage targets), and detours the obstructed feeder links of the solutions it gets back. Used on its own, HGSzeroX leaves that last step to the caller.

The name reads HGS with zero crossings (zeroX): unlike [Thibaut Vidal's HGS-CVRP](https://github.com/vidalt/HGS-CVRP), from which it derives, HGSzeroX enables crossing-free network routing: it enforces within the search, rather than by repairing its output afterwards, that no two inter-terminal links cross, and it measures how inter-terminal links obstruct feeder links.

The repository hosts both a standalone C++23 library (`cpp/`) derived from HGS-CVRP and its Python bindings (`src/hgszerox/`) built with [nanobind](https://github.com/wjakob/nanobind) and [scikit-build-core](https://github.com/scikit-build/scikit-build-core).

<!-- docs-intro-end -->
The documentation is at [hgszerox.readthedocs.io](https://hgszerox.readthedocs.io).

## Repository layout

```text
HGSzeroX/
├── cpp/                        # Standalone C++23 library (no Python dependency)
│   ├── include/hgszerox/       # Public C++ headers (Solve.h, Params.h, ...)
│   ├── src/                    # C++ implementation
│   └── tests/                  # C++ test suite (CTest target lib_test_cpp)
├── src/hgszerox/               # Python package and nanobind extension (_core.cpp)
└── tests/                      # pytest suite
    └── instances/              # OptiWindNet sites as test problems, shared with the C++ tests
```

## Python

<!-- docs-usage-start -->
### Installation

```bash
pip install hgszerox
```

Or from a local checkout:

```bash
pip install .
```

### Example

```python
import numpy as np
import hgszerox

# 2 x 3 grid of terminals, root below its middle
coords = np.array([(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (1, -1)], dtype=float)
d2root = np.hypot(*(coords[:-1] - coords[-1]).T)
links = np.array([(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (0, 4), (1, 3)])
link_length = np.hypot(*(coords[links[:, 0]] - coords[links[:, 1]]).T)
crossing_pairs = np.array([[7, 8]])  # links 0-4 and 1-3 cross

solution = hgszerox.solve(
    coords, d2root, links, link_length,
    crossing_pairs=crossing_pairs, capacity=3, time_limit=1.0, seed=1,
)
print(solution.length, solution.groups)
for entry in solution.pool:
    print(entry.length, entry.blockage, entry.linkbits, entry.groups)
```

See `help(hgszerox.solve)` for all arguments: `topology` (`'radial'` or `'ringed'`), integer terminal `inflow`, `unavailable` (inter-terminal and feeder links that may not be used, by their linkbits positions `e` and `E + t * R + r`; a solution using one is infeasible, and it is priced at its length: all lengths are finite), `blockage_targets` (optional per-`(t, r)` stand-in targets for obstructed feeder links, as rows of `coords`: a terminal, or an extra point between the terminals and the roots; geometric blockage is always computed in C++), `balanced`, feeder link count bounds `feeders_lb`, `feeders_ub` (over all roots; with rings, odd bounds round to the even counts within them), per-root bounds `root_feeders_lb`, `root_feeders_ub` (feeder links per root: one per subtree, two per ring at a single root, one at each root of a ring between two roots), `root_capacity` (a ring between two roots may open anywhere that keeps each arm within `capacity`, sharing its load as the root capacities require), initial solutions as packed big-endian `initial_linkbits` (`hgszerox.InitialSolutionError`, a `ValueError`, rejects malformed solutions or those violating load, feeder link, root, or crossing constraints; solutions using unavailable inter-terminal or feeder links are accepted into the infeasible subpopulation and immediately repaired), logging (`verbose`, `log_callback`), and search parameters (`hgszerox.DEFAULT_ALGO_PARAMS`). `hgszerox.link_blockmap(...)` exposes the geometric blockage computation directly.

Each call to `solve()` is an independent search, which releases the GIL while it runs, so several threads can solve at once (for instance, with different seeds):

```python
from concurrent.futures import ThreadPoolExecutor

with ThreadPoolExecutor() as pool:
    solutions = list(pool.map(lambda seed: hgszerox.solve(
        coords, d2root, links, link_length,
        crossing_pairs=crossing_pairs, capacity=3, seed=seed, time_limit=1.0,
    ), (1, 2)))
```

### Representation details

- **`d2root` & multi-root**: pass a 1D `(T,)` array for a single root, or a 2D `(T, R)` array for `R` roots. `coords` holds the `T` terminals, then any extra points that `blockage_targets` refers to, then the roots in the last `R` rows. `group_roots` gives the 0-based root index of each subtree in `groups`, or, in ringed topology, the pair `(first, last)` of the roots of the feeder links of each ring's first and last terminals (the `(open_root, walk, close_root)` form of OptiWindNet's ring routes).
- **Crossings** of inter-terminal links, as OptiWindNet models them: a link of the Delaunay triangulation crosses only the diagonal of the quadrilateral around it, and the diagonals across the sides of a triangle cross each other inside it. `crossing_pairs` is a `(P, 2)` array of links that cross, each link in at most one pair (a Delaunay link and its diagonal); `crossing_triples` is a `(Q, 3)` array of links that cross pairwise, `-1` for a missing member, each link in at most two triples (the diagonals across the sides of a triangle). No two links may cross in more than one pair or triple. `n_crossings` counts each two links used of a pair or triple.
- **`linkbits`**: packed big-endian `bytes` (`E` inter-terminal link bits followed by `T * R` feeder link bits in terminal-major order `E + t * R + r`, zero-padded to whole bytes) exposed on feasible `Solution` and `PoolEntry` objects. A ring of a single terminal has one feeder link bit at a single root, or one at each of two roots. `groups`, `group_roots`, and `ring_splits` are decoded lazily on first access.
- **Rings (`topology='ringed'`)**: each arm of a ring has capacity `capacity` (total load up to `2 * capacity`). For rings with unequal terminal inflows, `capacity` bounds the load on each side of the open point. `ring_splits` gives where each ring opens, as the number of terminals on the first arm of the corresponding `groups`: where the arm loads balance best, except that under root capacities rings between two roots open off-balance where the capacities need them to (blockage still assumes the balanced open point). Of two equally balanced open points, a ring between two roots leaves the larger arm on the lower-index root, and a ring at a single root opens at the longer inter-terminal link, as OptiWindNet does.

### Multi-threaded solves

`n_threads` above `1` runs one solve on several worker threads while the calling thread manages the population and commits finished offspring and crossing repairs as they complete. The default, `n_threads=1`, runs the same algorithm in the calling thread, one offspring at a time, and is deterministic; threaded solves (`n_threads > 1`) commit out of order and therefore depend on thread scheduling. `n_threads` must be at least `1` (`ValueError` otherwise).

Threads beyond the number of physical cores bring no gain, and the calling thread needs some CPU of its own. When running several solves concurrently, keep the number of concurrent solves times `n_threads` within the core count.

### Stopping and restarts

The search stops as soon as any active stopping criterion is met:

1. **Active solve time (`time_limit > 0`)** → `termination == "time_limit"`. Active solve time is the CPU time of the solver's threads plus the time they wait for each other, averaged over them (`Solution.time`): on an idle machine it equals wall-clock time, and under load the time other processes take is not counted, so the run takes longer.
2. **Total iterations (`max_iter > 0`)** → `termination == "iteration_limit"`
3. **Stagnation after `max_restarts` restarts (`max_restarts >= 0`)**: `n_iter_no_improvement` consecutive iterations pass without a relative cost improvement of at least `min_rel_improvement`, and `max_restarts` population restarts have already been performed → `termination == "no_improvement"`

`Solution` reports how the search went: `time` (active solve time), `tuning` (the population size chosen by `autotune`) and `tuning_iterations` (the iterations it expected the budget to allow), `iterations` (total across restarts), `n_restarts`, and when the best candidate was recorded: `discovery_time`, `discovery_restart` (restarts performed by then) and `discovery_iter` (iterations of that restart by then, counting the one in progress; `0` for a member of its initial population or an initial solution).

When stagnation occurs before `max_restarts` is reached (or whenever `max_restarts == -1`, the default), the population is restarted and the no-improvement counter resets. Because `max_restarts` defaults to `-1` (unlimited restarts), at least one stopping criterion must be active (`time_limit > 0`, `max_iter > 0`, or `max_restarts >= 0`); otherwise `ValueError` / `std::invalid_argument` is raised.

### Algorithm parameters (`DEFAULT_ALGO_PARAMS`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `subpop_size` | `45` | Members of each subpopulation: every insertion beyond that removes the worst member by biased fitness among those past their grace period (ignored when `autotune` is on) |
| `grace_period` | `20` | Insertions into its subpopulation during which a new member is not removed (less than `subpop_size`; HGS-CVRP's `mu` and `lambda` are `subpop_size - grace_period` and `2 * grace_period`; ignored when `autotune` is on) |
| `n_elite` | `4` | Number of elite individuals preserved for diversity |
| `n_close` | `5` | Closest individuals considered for diversity contribution |
| `n_iter_penalty_management` | `100` | Iterations between penalty updates |
| `target_feasible` | `0.2` | Target feasible ratio for penalty adaptation |
| `penalty_decrease` | `0.85` | Penalty multiplier when feasible ratio is above target |
| `penalty_increase` | `1.2` | Penalty multiplier when feasible ratio is below target |
| `seed` | `0` | Random seed |
| `n_iter_no_improvement` | `5000` | Consecutive iterations without improvement before restarting or stopping |
| `min_rel_improvement` | `1e-12` | Minimum relative cost improvement required to reset the no-improvement counter (`[0, 1)`) |
| `max_restarts` | `-1` | Maximum population restarts on stagnation (`-1` = unlimited, `0` = stop on first stagnation) |
| `max_iter` | `0` | Total iteration limit across restarts (`0` disables it) |
| `n_iter_traces` | `500` | Iterations between log trace lines |
| `time_limit` | `0.0` | Limit on active solve time in seconds, about wall-clock time on an idle machine (`0.0` disables it) |
| `use_swap_star` | `True` | Enable SWAP* neighborhood in local search |
| `n_threads` | `1` | Worker threads per solve (`1` = all in the calling thread) |
| `pool_size` | `65` | Maximum number of solutions kept in `pool` |
| `pool_max_dominators` | `3` | Maximum number of other pool entries that may dominate a solution in length and per-root blockage (`0` keeps only undominated solutions) |
| `autotune` | `True` | Size the population for the budget, ignoring `subpop_size` and `grace_period`: from the subpopulations of 45 and grace period of 20 it was calibrated with, start from 90, 45 or 22 individuals, the last with both halved, as `time_limit` or `max_iter` leave many, some or few iterations (`False` uses `subpop_size`, `grace_period` and `2 * subpop_size` initial individuals) |

<!-- docs-usage-end -->
### Running Python tests

```bash
pytest tests
```

Most tests solve OptiWindNet sites stored in `tests/instances`: one `.npz` per site with the problem arguments of `solve()` that OptiWindNet passes for it (coordinates, feeder and inter-terminal link lengths, unavailable inter-terminal and feeder links, crossing pairs and triples, optional blockage target overrides, and the inflow of sites with unequal turbine power), loaded by `tests.instances.load(name)`; `manifest.json` records where each came from. `python -m tests.instances.export [name ...]` rewrites them, and needs OptiWindNet, which the tests do not.

## C++ library
<!-- docs-cpp-start -->

The core solver in `cpp/` has no Python dependency and can be built standalone with CMake. Its tests also solve the sites of `tests/instances`, which a Python script with numpy writes as C++ at build time (pass `-DPython_EXECUTABLE=...` to choose the interpreter):

```bash
cmake -S cpp -B build-cpp -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=.venv/bin/python
cmake --build build-cpp
ctest --test-dir build-cpp --output-on-failure
```

Pass `-DHGS_CHECK_MOVES=ON` at configure time to verify local-search move pricing against full cost recomputation (slow, for debugging).

`cpp/CMakeLists.txt` provides the `hgszerox` shared library (`lib`), `hgszerox_static` static library (`lib_static`), and `objlib` object library, with public headers installed under `include/hgszerox/`:

```cpp
#include <hgszerox/Solve.h>

Problem problem;
// populate problem.VertexC, d2root, links, linkLength, crossingPairs, crossingTriples, capacity, ...
AlgorithmParameters params;  // the defaults
auto prepared = prepareProblem(problem);
SolveResult result = solveProblem(prepared, params);
```

<!-- docs-cpp-end -->
## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development setup, the checks and tests, and how to contribute.

<!-- docs-about-start -->
## References

- Vidal, T., Crainic, T. G., Gendreau, M., Lahrichi, N., & Rei, W. (2012). *A hybrid genetic algorithm for multidepot and periodic vehicle routing problems*. Operations Research, 60(3), 611–624.
- Vidal, T. (2022). *Hybrid genetic search for the CVRP: Open-source implementation and SWAP\* neighborhood*. Computers & Operations Research, 140, 105643.
- Nagata, Y., & Kobayashi, S. (2010). *A memetic algorithm for the pickup and delivery problem with time windows using selective route exchange crossover*. Parallel Problem Solving from Nature (PPSN XI), LNCS 6238, 536–545.
- Wouda, N. A., Lan, L., & Kool, W. (2024). *PyVRP: A high-performance VRP solver package*. INFORMS Journal on Computing, 36(4), 943–955.

## Acknowledgements

HGSzeroX derives from [HGS-CVRP](https://github.com/vidalt/HGS-CVRP) by Thibaut Vidal and its contributors: the genetic search, population management, local search (including SWAP\*) and Split of `cpp/` (`Genetic`, `Individual`, `LocalSearch`, `Params`, `Population`, `Split`) grew out of its code. Solution deduplication uses [xxHash](https://github.com/Cyan4973/xxHash) by Yann Collet, vendored unmodified in `cpp/third_party/xxhash/`.

## License

HGSzeroX is released under the MIT license (`LICENSE`), copyright 2026 Technical University of Denmark. The code derived from HGS-CVRP is also copyright 2020 Thibaut Vidal, under the MIT license (`cpp/LICENSE`), and the vendored xxHash is copyright 2012-2023 Yann Collet, under the BSD 2-Clause license (`cpp/third_party/xxhash/LICENSE`).

Every file states its copyright and license in [SPDX](https://spdx.dev/) form, in its header or in `REUSE.toml`, following the [REUSE specification](https://reuse.software/); the license texts are in `LICENSES/`.
<!-- docs-about-end -->
