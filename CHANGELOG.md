# v0.1.0

The first release of HGSzeroX, the Hybrid Genetic Search for capacitated, crossing-free network routing that [OptiWindNet](https://optiwindnet.readthedocs.io) uses for the cable routing of wind farms. It derives from [HGS-CVRP](https://github.com/vidalt/HGS-CVRP), by Thibaut Vidal.

## Features

- `hgszerox.solve()` partitions `T` terminals into radial subtrees (paths from a root) or rings (paths from a root to a root), connected to one root or several, and returns the best `Solution` found.
- No two inter-terminal links of a solution cross: crossings are given as OptiWindNet models them (`crossing_pairs` and `crossing_triples`), and the search enforces the rule rather than repairing its output afterwards.
- Constraints: the capacity of a subtree or of each arm of a ring, integer terminal `inflow`, `balanced` group loads, bounds on the number of feeders over all roots and per root, root capacities, and rings between two roots. Inter-terminal links and feeders listed as `unavailable` are never part of a feasible solution.
- Besides the best solution, a pool of the solutions that few others dominate in length and per-root blockage: how much the inter-terminal links obstruct the straight lines from the terminals to the roots, which OptiWindNet's detours depend on. `link_blockmap()` exposes the blockage computation, and `blockage_targets` adjusts it.
- Initial solutions as packed `initial_linkbits`, checked on entry (`InitialSolutionError`); those using unavailable connections are repaired.
- Stopping criteria: a limit on active solve time (`time_limit`), on iterations (`max_iter`), or on restarts after stagnation (`n_iter_no_improvement`, `min_rel_improvement`, `max_restarts`); `autotune` sizes the population for the budget.
- `n_threads` runs one solve on several threads. Each call to `solve()` releases the GIL, so independent solves can run in parallel threads, on free-threaded CPython too. A solve on one thread is deterministic for a given seed and platform.
- `Solution` reports the groups, their roots and the open points of rings, the length, blockage and `linkbits`, the violations of an infeasible solution, and how the search went (time, iterations, restarts, when the best solution was found, why the search stopped).
- The C++ library in `cpp/` solves the same problems without Python (`prepareProblem()` and `solveProblem()` of `Solve.h`).

## Packaging & Maintenance

- Requires Python 3.11 or newer and numpy. Wheels for Linux (glibc and musl) on x86-64 and ARM64, Windows on x86-64, and macOS on Apple silicon; the Linux x86-64 wheels need a CPU with the popcount instruction (any since 2008). The sdist builds with scikit-build-core and nanobind, and needs a C++23 compiler; `-DHGSZEROX_POPCNT=OFF` builds it for older x86-64 CPUs.
- Documentation at [hgszerox.readthedocs.io](https://hgszerox.readthedocs.io).
- Licensed under the MIT license, copyright Technical University of Denmark, with the code derived from HGS-CVRP also copyright Thibaut Vidal; the vendored xxHash is under the BSD 2-Clause license. Every file states its copyright and license in SPDX form, following the REUSE specification.
