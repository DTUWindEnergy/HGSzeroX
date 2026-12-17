# Benchmarks

`python -m benchmarks` provides one harness (`build`, `run`, `compare`, `sample`) shared across two suites:

- `detoured` (default): the reference benchmark of search quality, measuring the detoured length OptiWindNet delivers on 416 instances against the best known solutions.
- `sites`: a quick check on the six test sites of `tests/instances` through `hgszerox.solve` (no OptiWindNet needed). It covers few instances and ignores detours: use it as a quick check, not to judge search quality.

## Workflow

Run from the root of the repository:

```sh
# 1. Build importable hgszerox packages from a git revision or the working tree
python -m benchmarks build --ref main --out ../builds/main
python -m benchmarks build --worktree --out ../builds/new

# 2. Run a suite (default: --suite detoured; @1000 offsets a build's seeds for the noise floor)
export OPTIWINDNET_PATH=.../OptiWindNet  OPTIWINDNET_GRAPHDB=.../graphdb.v4.sqlite
python -m benchmarks run --build main=../builds/main --build new=../builds/new \
    --build noise@1000=../builds/main --seeds 3 --limits 0.4,2

# Or run the test-sites suite (no OptiWindNet required)
python -m benchmarks run --suite sites --build main=../builds/main --build new=../builds/new \
    --build noise@1000=../builds/main

# 3. Compare against the best known solutions, paired by instance (suite auto-detected)
python -m benchmarks compare artifacts/benchmarks/detoured_<timestamp>.parquet --baseline main
```

- `--out` defaults to `artifacts/benchmarks/<suite>_<YYYYMMDD_HHMMSS>.parquet` (gitignored).
- `--kinds` restricts the run to a subset of the suite's kinds; `--env NAME:KEY=VALUE` and `--option NAME:KEY=JSON` set environment variables and solver options (such as `pool_size`) per build.
- Concurrent solves (`--jobs`) default to `physical_cores // threads`: the time limit counts CPU time, and a solve sharing a core through simultaneous multithreading does less work per CPU second, which shortens its effective budget, misleads autotune and adds noise. A laptop CPU also runs faster with fewer busy cores, so budgets are only comparable between runs of the same concurrency; builds of one run share the load alike.
- `compare` reports, per build, kind and limit, the gap to the best known length and the share of runs matching it (plus pool/detour diagnostics for `detoured`). Paired differences average the seeds of an instance first, so the instance is the unit; use a noise build (`NAME@1000=DIR`) to see how large a difference has to be.
- `sample` picks the `detoured` instances anew (deterministic for a given `--seed` and graphdb), and records graphdb's references in `benchmarks/data/detoured_best_known.parquet`.

## Suites

### `detoured` (default)

OptiWindNet does not deliver the shortest solution of a search but the pool entry of least detoured length (`HGSzeroX.best_routeset`): it detours the pool entries in order of length with PathFinder and stops once the next entry is no shorter than the best detoured length so far. A solution longer than the best one by less than the best one's detours may therefore be the one delivered. The suite solves each instance with OptiWindNet's own HGSzeroX wrapper, detours the pool the same way, and measures `detoured_length` against the **best known** solution.

#### Tracked data (`benchmarks/data/`)

- `detoured_instances.parquet`: 416 instances picked by `sample` (`benchmarks/sample.py`):
  - `radial` (120) and `ringed` (40): single-root graphdb instances of capacity ≥ 5 whose MILP routeset needed detours and ran for over an hour, in the upper half of that routeset's detour share, stratified by size;
  - `multiroot` and `multiroot_ringed` (128 each): the 16 multi-root locations of OptiWindNet's repository (the easiest four left out) at capacities 5–12, with unit inflows.
- `detoured_best_known.parquet`: the best known solution of every `(digest, kind, capacity)` instance (`detoured_length`, `solution_length`, packed binary `linkbits`, detour count `D`, `hgszerox_version`, `optiwindnet_version`, and provenance, or `graphdb_routeset` and `graphdb_solver` for graphdb references). **`run` updates it** under a file lock whenever a solve delivers a shorter detoured network, and `sample` whenever a graphdb routeset is shorter; graphdb itself is only read. Commit it after a run that improves it.

### `sites`

Solves the six test sites of `tests/instances` (`london`, `morayeast`, `walneyext`, `triborkum`, `cazzaro_2022`, `neart`, all by default) at radial and ringed topologies and capacities `6,8,10` (inflow sites keep their quantized capacity), using `hgszerox.solve` directly. Improvements are merged into `benchmarks/data/sites_best_known.parquet`. Restricting `--sites` to fewer sites is suitable for smoke tests only, never for judging search quality.

## Requirements

- In the Python environment, the `bench` dependency group (`pip install --group bench`): polars, CMake and nanobind for `build`, and psutil to count physical cores.
- For `detoured` and `sample` only:
  - an OptiWindNet checkout with the HGSzeroX wrapper (`optiwindnet.metaheuristics.hgszerox`), importable or given with `--optiwindnet` or `$OPTIWINDNET_PATH`, along with OptiWindNet's dependencies;
  - OptiWindNet's graph database (`graphdb.v4.sqlite`) for the graphdb instances: `--graphdb` or `$OPTIWINDNET_GRAPHDB`.

## Harness tests

Unit tests for the harness (no OptiWindNet required) live in `benchmarks/tests/` and run with `pytest benchmarks/tests`.
