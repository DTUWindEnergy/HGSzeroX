# HGSzeroX

**Hybrid Genetic Search for capacitated, non-crossing collection and distribution networks**

`HGSzeroX` (`hgszerox`) solves single- and multi-root network design problems where `T` terminals (numbered from `0`) are partitioned into radial subtrees (paths from a root) or rings (cycles through a root). Each group is an ordered sequence of terminals joined by links and connected to a root by feeders: a subtree by one feeder, at the end listed first; a ring by one feeder at each end (attached to the same root).

Only the given links and finite feeders may be used, no two links in `conflict_pairs` may both be used, and the number of groups and their loads must stay within the given bounds. The search penalizes solutions that break these rules and never returns one as feasible.

Besides the best solution, `solve()` returns a pool of the solutions that few others dominate in length and blockage, the sum of the blockage of their links (how much they obstruct the straight lines from the terminals to the root along which feeders run).

`HGSzeroX` was developed for [OptiWindNet](https://github.com/DTUWindEnergy/OptiWindNet) (wind farm cable routing), which remains its original target user and the recommended way to use the solver to its fullest—handling graph construction, conflict-pair and blockage generation, and post-processing.

The repository hosts both a standalone C++17 library (`cpp/`) derived from [Thibaut Vidal's HGS-CVRP](https://github.com/vidalt/HGS-CVRP) and its Python bindings (`src/hgszerox/`) built with [nanobind](https://github.com/wjakob/nanobind) and [scikit-build-core](https://github.com/scikit-build/scikit-build-core).

## Repository layout

```text
HGSzeroX/
├── cpp/                        # Standalone C++17 library (no Python dependency)
│   ├── include/hgszerox/       # Public C++ headers (Solve.h, AlgorithmParameters.h, ...)
│   ├── src/                    # C++ implementation
│   └── tests/                  # C++ test suite (CTest target lib_test_cpp)
├── src/hgszerox/               # Python package and nanobind extension (_core.cpp)
└── tests/                      # pytest suite
```

## Python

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
VertexC = np.array([(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 1), (1, -1)], dtype=float)
d2root = np.hypot(*(VertexC[:-1] - VertexC[-1]).T)
links = np.array([(0, 1), (1, 2), (3, 4), (4, 5), (0, 3), (1, 4), (2, 5), (0, 4), (1, 3)])
link_length = np.hypot(*(VertexC[links[:, 0]] - VertexC[links[:, 1]]).T)
conflict_pairs = np.array([[7, 8]])  # links 0-4 and 1-3 cross

solution = hgszerox.solve(
    VertexC, d2root, links, link_length,
    crossing_pairs=crossing_pairs, crossing_triples=crossing_triples,
    capacity=3, time_limit=1.0, seed=1,
)
print(solution.length, solution.groups)
for entry in solution.pool:
    print(entry.length, entry.blockage, entry.linkbits, entry.groups)
```

See `help(hgszerox.solve)` for all arguments: `topology` (`'radial'` or `'ringed'`), integer terminal `inflow`, `blockage_targets` and `blockage_coords` (geometric line-of-sight blockage is always computed in C++ from `VertexC` and finite `links`; `hgszerox.link_blockmap` exposes the same computation directly), `balanced`, feeder count bounds `feeders_lb`, `feeders_ub` (over all roots; with rings, odd bounds round to the even counts within them), per-root bounds `root_feeders_lb`, `root_feeders_ub` (feeders per root: one per subtree, two per ring at a single root, one at each root of a ring between two roots), `root_capacity` (a ring between two roots may open anywhere that keeps each arm within `capacity`, sharing its load as the root capacities require), initial seeds (`initial_solutions` or packed big-endian `initial_linkbits`), logging (`verbose`, `log_callback`), and search parameters (`hgszerox.DEFAULT_ALGO_PARAMS`).

Each call to `solve()` prepares the problem and runs an independent search with the GIL released, so several calls can run concurrently from Python threads:

```python
from concurrent.futures import ThreadPoolExecutor

with ThreadPoolExecutor(max_workers=2) as pool:
    futures = [
        pool.submit(
            hgszerox.solve,
            VertexC, d2root, links, link_length,
            crossing_pairs=crossing_pairs, crossing_triples=crossing_triples,
            capacity=3, seed=seed, time_limit=1.0,
        )
        for seed in (1, 2)
    ]
    solutions = [f.result() for f in futures]
```

### Representation details

- **`d2root` & multi-root**: pass a 1D `(T,)` array for a single root (`VertexC` of shape `(T + 1, 2)`), or a 2D `(T, R)` array for `R` roots (`VertexC` of shape `(T + R, 2)` with roots in the last `R` rows). `group_roots` gives the 0-based root index of each group in `groups`.
- **Crossings**, as OptiWindNet models them: a link of the Delaunay triangulation crosses only the diagonal of the quadrilateral around it, and the diagonals across the sides of a triangle cross each other inside it. Pass `crossing_pairs` of shape `(P, 2)` (each link in at most one pair) and `crossing_triples` of shape `(Q, 3)` (`-1` for a missing member, each link in at most two triples); no two links may cross in more than one pair or triple.
- **`linkbits`**: packed big-endian `bytes` (`E` terminal-link bits followed by `T * R` feeder bits in terminal-major order `E + t * R + r`, with valid bit count `n_link_bits`) exposed on feasible `Solution` and `PoolEntry` objects. `groups`, `group_roots`, and `ring_splits` are decoded lazily on first access.
- **Rings (`topology='ringed'`)**: each arm of a ring has capacity `capacity` (total load up to `2 * capacity`). For rings with unequal terminal inflows, `capacity` bounds the load on each side of the open point. `ring_splits` gives where each ring opens, as the number of terminals on the first arm of the corresponding `groups`: where the arm loads balance best, except that under root capacities rings between two roots open off-balance where the capacities need them to. Of two equally balanced open points, a ring between two roots leaves the larger arm on the lower-index root, and a ring at a single root opens at the longer link, as OptiWindNet does.

### Multi-threaded solves

`num_threads` above `1` runs one solve on several worker threads while the calling thread manages the population and commits finished offspring and crossing repairs as they complete. The default, `num_threads=1`, runs the deterministic serial algorithm; threaded solves (`num_threads > 1`) commit out of order and therefore depend on thread scheduling. `num_threads` must be at least `1` (`ValueError` otherwise).

Threads beyond the number of physical cores bring no gain, and the calling thread needs some CPU of its own. When running several solves concurrently, keep the number of concurrent solves times `num_threads` within the core count.

### Algorithm parameters (`DEFAULT_ALGO_PARAMS`)

| Parameter | Default | Description |
| :--- | :--- | :--- |
| `mu` | `25` | Minimum population size |
| `lambda_` | `40` | Generation size (offspring created before survivor selection) |
| `nb_elite` | `4` | Number of elite individuals preserved for diversity |
| `nb_close` | `5` | Closest individuals considered for diversity contribution |
| `nb_iter_penalty_management` | `100` | Iterations between penalty updates |
| `target_feasible` | `0.2` | Target feasible ratio for penalty adaptation |
| `penalty_decrease` | `0.85` | Penalty multiplier when feasible ratio is above target |
| `penalty_increase` | `1.2` | Penalty multiplier when feasible ratio is below target |
| `seed` | `0` | Random seed |
| `nb_iter_no_improvement` | `20000` | Consecutive iterations without improvement before restarting or stopping |
| `min_rel_improvement` | `1e-12` | Minimum relative cost improvement required to reset the no-improvement counter |
| `max_restarts` | `-1` | Maximum population restarts on stagnation (`-1` = unlimited, `0` = stop on first stagnation) |
| `max_iter` | `0` | Total iteration limit across restarts (`0` = unlimited) |
| `nb_iter_traces` | `500` | Iterations between log trace lines |
| `time_limit` | `0.0` | Active solve time limit in seconds (`0.0` disables it) |
| `use_swap_star` | `True` | Enable SWAP* neighborhood in local search |
| `num_threads` | `1` | Worker threads per solve (`1` = serial) |
| `pool_size` | `65` | Maximum number of solutions kept in `pool` |
| `pool_max_dominators` | `2` | Maximum other pool entries that may dominate a kept solution in `(length, blockage[0], ..., blockage[R-1])` (`0` = Pareto front) |
| `autotune` | `True` | Size `mu`, `lambda_`, and the initial population for the time or iteration budget |

### Running Python tests

```bash
pytest tests
```

## C++ library

The core solver in `cpp/` has no Python dependency and can be built and tested standalone with CMake:

```bash
cmake -S cpp -B build-cpp -DCMAKE_BUILD_TYPE=Release
cmake --build build-cpp
ctest --test-dir build-cpp --output-on-failure
```

Pass `-DHGS_CHECK_MOVES=ON` at configure time to verify local-search move pricing against full cost recomputation (slow, for debugging).

`cpp/CMakeLists.txt` provides the `hgszerox` shared library (`lib`), `hgszerox_static` static library (`lib_static`), and `objlib` object library, with public headers installed under `include/hgszerox/`:

```cpp
#include <hgszerox/AlgorithmParameters.h>
#include <hgszerox/Solve.h>

Problem problem;
// populate problem.VertexC, d2root, links, linkLength, conflictPairs, capacity, ...
AlgorithmParameters params = default_algorithm_parameters();
auto prepared = prepareProblem(problem);
SolveResult result = solveProblem(prepared, params);
```

## References

- Vidal, T., Crainic, T. G., Gendreau, M., Lahrichi, N., & Rei, W. (2012). *A hybrid genetic algorithm for multidepot and periodic vehicle routing problems*. Operations Research, 60(3), 611–624.
- Vidal, T. (2022). *Hybrid genetic search for the CVRP: Open-source implementation and SWAP\* neighborhood*. Computers & Operations Research, 140, 105643.
- Nagata, Y., & Kobayashi, S. (2010). *A memetic algorithm for the pickup and delivery problem with time windows using selective route exchange crossover*. Parallel Problem Solving from Nature (PPSN XI), LNCS 6238, 536–545.
- Wouda, N. A., Lan, L., & Kool, W. (2024). *PyVRP: A high-performance VRP solver package*. INFORMS Journal on Computing, 36(4), 943–955.

## License

MIT — see `LICENSE` (`HGSzeroX`) and `cpp/LICENSE` (`HGS-CVRP`).
