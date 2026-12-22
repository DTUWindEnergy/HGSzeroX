# v0.1.0

[Commit history since the last commit of HGS-CVRP](https://github.com/DTUWindEnergy/HGSzeroX/compare/1a927955...v0.1.0)

The first release of HGSzeroX, the Hybrid Genetic Search enabling crossing-free routing of capacitated networks that [OptiWindNet](https://optiwindnet.readthedocs.io) uses for the cable routing of wind farms. It derives from [HGS-CVRP](https://github.com/vidalt/HGS-CVRP), by Thibaut Vidal, and this section lists what changed from there.

## Important Changes

- **Routing for network infrasctructure design instead vehicles:** a problem has terminals, one or more roots, a sparse set of available inter-terminal links with their lengths, and the lengths of the feeder links. Terminals have maximum degree 2, and strings of terminals may be simple paths or may close a ring with one or two roots (root interconnection is implicit). [25627c04](https://github.com/DTUWindEnergy/HGSzeroX/commit/25627c04) [a19212e4](https://github.com/DTUWindEnergy/HGSzeroX/commit/a19212e4)
- **C++ library only:** the command-line executable, the C interface, and the CVRPLIB reader and instances were removed. The library is in `cpp/`, with `prepareProblem()` and `solveProblem()` of `Solve.h` as its interface. [96fb802b](https://github.com/DTUWindEnergy/HGSzeroX/commit/96fb802b) [12a1282a](https://github.com/DTUWindEnergy/HGSzeroX/commit/12a1282a) [13a2397f](https://github.com/DTUWindEnergy/HGSzeroX/commit/13a2397f)
- **Population parameters:** `subpop_size` (45) and `grace_period` (20) replace `mu` and `lambda`, which correspond to `subpop_size - grace_period` and `2 * grace_period`. `autotune`, on by default, ignores both. [f6431807](https://github.com/DTUWindEnergy/HGSzeroX/commit/f6431807) [805aab0c](https://github.com/DTUWindEnergy/HGSzeroX/commit/805aab0c)
- **Search neighborhood:** `nbGranular` was removed: the neighbors of a terminal are all those it has an available link to. [ce2eb0b0](https://github.com/DTUWindEnergy/HGSzeroX/commit/ce2eb0b0)
- **Stagnation:** `n_iter_no_improvement` replaces `nbIter`, and its default falls from 20000 to 5000. [4bba7e5f](https://github.com/DTUWindEnergy/HGSzeroX/commit/4bba7e5f) [9c6510f3](https://github.com/DTUWindEnergy/HGSzeroX/commit/9c6510f3)
- **Names:** counts are prefixed with `n` instead of `nb`, and the Python parameters are in snake_case. [97e80413](https://github.com/DTUWindEnergy/HGSzeroX/commit/97e80413)

## Features & Improvements

### Problem

- **Python package:** `hgszerox.solve()` takes the problem as plain arrays and returns the best `Solution` found. [597e31a5](https://github.com/DTUWindEnergy/HGSzeroX/commit/597e31a5) [fc315a58](https://github.com/DTUWindEnergy/HGSzeroX/commit/fc315a58)
- **Crossings:** no two inter-terminal links of a feasible solution cross. Crossings are given as OptiWindNet models them, in `crossing_pairs` and `crossing_triples`; the genetic search explores without penalizing them, and promising solutions have theirs repaired within the search. [85101093](https://github.com/DTUWindEnergy/HGSzeroX/commit/85101093) [18a75621](https://github.com/DTUWindEnergy/HGSzeroX/commit/18a75621)
- **Radial and ringed topologies:** `capacity` bounds the load of a subtree or of each arm of a ring, also with unequal terminal `inflow`, and `balanced` evens out the group sizes. `ring_splits` reports the link that touches both arms. [25627c04](https://github.com/DTUWindEnergy/HGSzeroX/commit/25627c04) [ce2eb0b0](https://github.com/DTUWindEnergy/HGSzeroX/commit/ce2eb0b0) [014f7dd9](https://github.com/DTUWindEnergy/HGSzeroX/commit/014f7dd9) [81886091](https://github.com/DTUWindEnergy/HGSzeroX/commit/81886091)
- **Multiple roots:** terminals are assigned to roots by the search, and a ring may connect two roots. [a19212e4](https://github.com/DTUWindEnergy/HGSzeroX/commit/a19212e4)
- **Feeder and root bounds:** `feeders_lb` and `feeders_ub` bound the total number of feeders, `root_feeders_lb` and `root_feeders_ub` those of each root, and `root_capacity` the load of each root. [ce2eb0b0](https://github.com/DTUWindEnergy/HGSzeroX/commit/ce2eb0b0) [caf721bb](https://github.com/DTUWindEnergy/HGSzeroX/commit/caf721bb)
- **Unavailable links:** inter-terminal and feeder links listed in `unavailable` keep their positions and lengths, but are never part of a feasible solution. [364cdc7d](https://github.com/DTUWindEnergy/HGSzeroX/commit/364cdc7d)
- **Initial solutions:** `initial_linkbits` takes solutions in the packed format that solutions are returned in. Those using unavailable links go through a repair attempt; malformed or otherwise infeasible ones raise `InitialSolutionError`. [bdc899ea](https://github.com/DTUWindEnergy/HGSzeroX/commit/bdc899ea) [041425ac](https://github.com/DTUWindEnergy/HGSzeroX/commit/041425ac)

### Solutions

- **Solution pool:** `Solution.pool` holds up to `pool_size` feasible solutions, kept across restarts, that at most `pool_max_dominators` others dominate in length and per-root blockage. [20279c7b](https://github.com/DTUWindEnergy/HGSzeroX/commit/20279c7b) [25627c04](https://github.com/DTUWindEnergy/HGSzeroX/commit/25627c04) [746aef54](https://github.com/DTUWindEnergy/HGSzeroX/commit/746aef54) [5e28f4cf](https://github.com/DTUWindEnergy/HGSzeroX/commit/5e28f4cf)
- **Blockage:** counts, for each root, how many times inter-terminal links cross the straight lines of the feeder links to it. `blockage_targets` replaces or skips the ends of these lines, and `link_blockmap()` exposes the geometric computation. [746aef54](https://github.com/DTUWindEnergy/HGSzeroX/commit/746aef54) [364cdc7d](https://github.com/DTUWindEnergy/HGSzeroX/commit/364cdc7d) [5e28f4cf](https://github.com/DTUWindEnergy/HGSzeroX/commit/5e28f4cf)
- **Link bits:** a solution is identified by the inter-terminal and feeder links it uses, exposed as packed `linkbits` in OptiWindNet's layout; `groups`, `group_roots` and `ring_splits` are decoded from them on first access. [41e692e0](https://github.com/DTUWindEnergy/HGSzeroX/commit/41e692e0) [a19212e4](https://github.com/DTUWindEnergy/HGSzeroX/commit/a19212e4) [fc315a58](https://github.com/DTUWindEnergy/HGSzeroX/commit/fc315a58)
- **Search report:** `Solution` tells the violations of an infeasible solution, the solve time, iterations and restarts, when the best solution was found, and why the search stopped. [13a2397f](https://github.com/DTUWindEnergy/HGSzeroX/commit/13a2397f) [4bba7e5f](https://github.com/DTUWindEnergy/HGSzeroX/commit/4bba7e5f) [ff366dce](https://github.com/DTUWindEnergy/HGSzeroX/commit/ff366dce)

### Search

- **Multi-threaded solves:** `n_threads` runs one solve on several worker threads. With one thread, the default, a solve limited by iterations is deterministic. [db84918f](https://github.com/DTUWindEnergy/HGSzeroX/commit/db84918f) [af4c2104](https://github.com/DTUWindEnergy/HGSzeroX/commit/af4c2104) [dfd1e37d](https://github.com/DTUWindEnergy/HGSzeroX/commit/dfd1e37d)
- **Concurrent solves:** `solve()` releases the GIL, supports free-threaded CPython, and gives each solve its own log. [75b8d056](https://github.com/DTUWindEnergy/HGSzeroX/commit/75b8d056) [597e31a5](https://github.com/DTUWindEnergy/HGSzeroX/commit/597e31a5)
- **Stopping criteria:** `max_iter` limits the total iterations and `max_restarts` the restarts after stagnation, besides `time_limit`; `min_rel_improvement` sets what counts as an improvement. [4bba7e5f](https://github.com/DTUWindEnergy/HGSzeroX/commit/4bba7e5f)
- **Active solve time:** `time_limit` bounds the CPU time of the solver's threads plus the time they wait for each other, averaged over them, so other processes do not use up the budget. [ff366dce](https://github.com/DTUWindEnergy/HGSzeroX/commit/ff366dce)
- **Autotune:** `autotune` sizes the population for the iterations that the time or iteration limit is expected to allow; `Solution.tuning` and `Solution.tuning_iterations` report its choice and its estimate. [ff366dce](https://github.com/DTUWindEnergy/HGSzeroX/commit/ff366dce) [805aab0c](https://github.com/DTUWindEnergy/HGSzeroX/commit/805aab0c) [cb0e01bf](https://github.com/DTUWindEnergy/HGSzeroX/commit/cb0e01bf)
- **SREX crossover:** selective route exchange, which combines whole routes of the parents, replaces the OX crossover. [e3bafc5d](https://github.com/DTUWindEnergy/HGSzeroX/commit/e3bafc5d)
- **Root reassignment:** a local search move changes the root of a subtree or of either end of a ring. [caf721bb](https://github.com/DTUWindEnergy/HGSzeroX/commit/caf721bb)
- **SWAP\* route pairs:** SWAP\* tries the pairs of routes with links between them, instead of those with overlapping circle sectors. [e3bafc5d](https://github.com/DTUWindEnergy/HGSzeroX/commit/e3bafc5d)
- **Scale-relative tolerances:** comparisons depend on the lengths of the problem instead of a fixed `1e-5`, so coordinates may be in any unit. [697f0138](https://github.com/DTUWindEnergy/HGSzeroX/commit/697f0138)

## Bug Fixes

- **SWAP\* pruning:** its quick filter no longer discards improving moves where reinserting a terminal in the place of the other saves cost. [70a9cfdb](https://github.com/DTUWindEnergy/HGSzeroX/commit/70a9cfdb)
- **Exceptions:** errors are thrown as standard C++ exceptions instead of bare strings. [75b8d056](https://github.com/DTUWindEnergy/HGSzeroX/commit/75b8d056)

## Performance

- **Local search:** symmetric moves are evaluated once, unpromising moves are pruned earlier, and SWAP\* runs only once the other moves find no improvement. [02e5914d](https://github.com/DTUWindEnergy/HGSzeroX/commit/02e5914d) [8cfa8c96](https://github.com/DTUWindEnergy/HGSzeroX/commit/8cfa8c96) [a2a08349](https://github.com/DTUWindEnergy/HGSzeroX/commit/a2a08349)
- **Inherited routes:** the local search of an offspring skips the moves among routes copied unchanged from the same parent. [a2a08349](https://github.com/DTUWindEnergy/HGSzeroX/commit/a2a08349)
- **Survivor selection:** each insertion into a full subpopulation removes its worst member, instead of a batch being removed at intervals. [a905bd74](https://github.com/DTUWindEnergy/HGSzeroX/commit/a905bd74)
- **Duplicates:** copies of a member are kept out of its subpopulation, and duplicates are detected by hashing link bits with xxHash. [a0df7956](https://github.com/DTUWindEnergy/HGSzeroX/commit/a0df7956) [66e76043](https://github.com/DTUWindEnergy/HGSzeroX/commit/66e76043) [8b8487fe](https://github.com/DTUWindEnergy/HGSzeroX/commit/8b8487fe)
- **Diversity:** the distance between two solutions is the normalized number of links they differ in, counted mostly by bit operations and kept in a table. Parent selection computes the biased fitness of only the two members drawn, and survivor selection keeps its diversity ranking between removals instead of sorting anew. [41e692e0](https://github.com/DTUWindEnergy/HGSzeroX/commit/41e692e0) [e83bf538](https://github.com/DTUWindEnergy/HGSzeroX/commit/e83bf538) [9fc22763](https://github.com/DTUWindEnergy/HGSzeroX/commit/9fc22763) [dc89d4c7](https://github.com/DTUWindEnergy/HGSzeroX/commit/dc89d4c7)

## Refactoring & Maintenance

- **Packaging:** the package requires Python 3.11 or newer and numpy. Wheels cover Linux (glibc and musl) on x86-64 and ARM64, Windows on x86-64, and macOS 14 or newer on Apple silicon. [597e31a5](https://github.com/DTUWindEnergy/HGSzeroX/commit/597e31a5) [9b1b2a7a](https://github.com/DTUWindEnergy/HGSzeroX/commit/9b1b2a7a) [c5ef8ee8](https://github.com/DTUWindEnergy/HGSzeroX/commit/c5ef8ee8) [795acb2f](https://github.com/DTUWindEnergy/HGSzeroX/commit/795acb2f)
- **C++23:** the library and the sdist need a C++23 compiler, such as GCC 13, Xcode 16 or a recent MSVC. [9b1b2a7a](https://github.com/DTUWindEnergy/HGSzeroX/commit/9b1b2a7a) [4d3d6a69](https://github.com/DTUWindEnergy/HGSzeroX/commit/4d3d6a69)
- **Popcount instruction:** x86-64 builds with GCC or Clang, Linux wheels included, need a CPU with it (any since 2008); `-DHGSZEROX_POPCNT=OFF` builds for older ones. [dc89d4c7](https://github.com/DTUWindEnergy/HGSzeroX/commit/dc89d4c7)
- **System xxHash:** `-DHGSZEROX_SYSTEM_XXHASH=ON` uses the system's `xxhash.h` instead of the vendored copy. [18ae9bdf](https://github.com/DTUWindEnergy/HGSzeroX/commit/18ae9bdf)
- **Licensing:** HGSzeroX is under the MIT license, copyright Technical University of Denmark, with the code derived from HGS-CVRP also copyright Thibaut Vidal; the vendored xxHash is under the BSD 2-Clause license. Every file states its own in SPDX form, following REUSE. [7b8bff6f](https://github.com/DTUWindEnergy/HGSzeroX/commit/7b8bff6f)
- **Tests:** the Python and C++ suites solve seven OptiWindNet sites, on Linux, Windows and macOS. [597e31a5](https://github.com/DTUWindEnergy/HGSzeroX/commit/597e31a5) [694606ba](https://github.com/DTUWindEnergy/HGSzeroX/commit/694606ba)
- **Benchmarks:** `python -m benchmarks` compares builds on OptiWindNet instances by the length of their solutions after detours. [f91d952a](https://github.com/DTUWindEnergy/HGSzeroX/commit/f91d952a)
- **Code checks:** CI runs ruff on the Python code, and clang-tidy and extra compiler warnings on the C++ code; pyrefly checks types in the pre-commit hooks. [e45d6f9b](https://github.com/DTUWindEnergy/HGSzeroX/commit/e45d6f9b) [f98d725b](https://github.com/DTUWindEnergy/HGSzeroX/commit/f98d725b) [b781920f](https://github.com/DTUWindEnergy/HGSzeroX/commit/b781920f)

## Documentation

- **Website:** [hgszerox.readthedocs.io](https://hgszerox.readthedocs.io) covers usage, the Python API and the C++ library. [6a75c041](https://github.com/DTUWindEnergy/HGSzeroX/commit/6a75c041) [17d8a5a8](https://github.com/DTUWindEnergy/HGSzeroX/commit/17d8a5a8)
- **Contributing guide:** `CONTRIBUTING.md` describes the development setup, checks and tests. [90c2dfa6](https://github.com/DTUWindEnergy/HGSzeroX/commit/90c2dfa6)
