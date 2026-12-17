# Contributing to HGSzeroX

HGSzeroX's primary development repository is hosted on a private GitLab instance belonging to the [Department of Wind and Energy Systems](https://wind.dtu.dk/) at the [Technical University of Denmark (DTU)](https://www.dtu.dk/english), and mirrored to GitHub, where its CI runs and its releases are made. Contributions are welcome through either; see [Repository access and contribution paths](#repository-access-and-contribution-paths) for the two paths.

## Development setup

HGSzeroX needs Python, CMake and a C++23 compiler, of the versions that `pyproject.toml` and `cpp/CMakeLists.txt` require. In an activated development environment, install the package and the tools used by the checks:

```sh
git clone https://github.com/DTUWindEnergy/HGSzeroX.git
# With GitLab access, use instead:
# git clone https://gitlab.windenergy.dtu.dk/TOPFARM/HGSzeroX.git
cd HGSzeroX
pip install -e . --group dev
prek install
```

The `dev` dependency group of `pyproject.toml` gathers the `test`, `lint`, `bench` and `docs` groups, which can also be installed on their own (`--group` needs pip 25.1 or newer). The installation builds the C++ extension: after changing the C++ code, run `pip install -e .` again. Ruff, the linter and formatter of the Python code, is supplied through prek from the version pinned in `.pre-commit-config.yaml`. `prek install` adds the commit hook; the same configuration can also be run with `pre-commit` if that is already part of your workflow.

The `lint` group includes [clang-tidy](https://clang.llvm.org/extra/clang-tidy/), for linting the C++ code; applying its fixes with `run-clang-tidy` needs `clang-apply-replacements`, from LLVM's clang tools.

## Repository access and contribution paths

For most external contributors, the practical route is to open a pull request against the [public GitHub mirror](https://github.com/DTUWindEnergy/HGSzeroX). The maintainers will coordinate moving the contribution to GitLab for integration. GitLab access is not required to propose a change.

Contributors who already have access to the [DTU Wind Energy GitLab project](https://gitlab.windenergy.dtu.dk/TOPFARM/HGSzeroX) can instead open a merge request against `main` there.

[GitLab access can be requested](https://gitlab.windenergy.dtu.dk/users/sign_up), with different procedures for DTU and external contributors:

- DTU employees, students, and other holders of a `dtu.dk` account should not register a new account; sign in through the DTU login using the existing DTU credentials.
- External users must first register with a valid academic or recognized-company email address. After a site administrator approves the account, contact the project's main developer to request access to the private repository.

Contributions accepted into HGSzeroX are distributed under the project's [MIT License](LICENSE). Submit only work that you have the right to contribute under those terms.

Questions and bug reports can be opened on the [GitHub issue tracker](https://github.com/DTUWindEnergy/HGSzeroX/issues).

## Checks and tests

### Python

The commit hook runs Ruff on the Python files, then type-checks the project with [Pyrefly](https://pyrefly.org/). Ruff may fix or reformat files in place; if that aborts a commit, review the changes, stage them, and commit again. To run the checks across the repository, and the tests:

```sh
prek run --all-files
pytest tests
```

Most tests solve the OptiWindNet sites stored in `tests/instances` (see the README).

### C++

The C++ library has a test suite of its own, which solves the same sites: a Python script with numpy writes them as C++ at build time (`-DPython_EXECUTABLE` chooses the interpreter).

```sh
cmake -S cpp -B build-cpp -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE="$(which python)"
cmake --build build-cpp --parallel
ctest --test-dir build-cpp --output-on-failure
```

clang-tidy checks the library, its tests and the Python extension with the checks of `.clang-tidy`, which also gives the reasons for those left out, and the compilers check them with extra warnings. `cpp/CMakeLists.txt` has three options for them:

- `HGSZEROX_WARNINGS`: extra compiler warnings, on by default when `cpp/` is built on its own, off in builds of the Python package;
- `HGSZEROX_WERROR`: compiler warnings as errors;
- `HGSZEROX_CLANG_TIDY`: clang-tidy on every file compiled, its findings as errors.

```sh
cmake -S cpp -B build-lint -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE="$(which python)" \
    -DHGSZEROX_WERROR=ON -DHGSZEROX_CLANG_TIDY=ON
cmake --build build-lint --parallel
```

Every build also writes `compile_commands.json`, so clang-tidy can run without rebuilding, and apply the fixes it has:

```sh
run-clang-tidy -p build-lint 'cpp/(src|tests)/[^/]*\.cpp$'
run-clang-tidy -p build-lint -fix -checks='-*,<check>' 'cpp/(src|tests)/[^/]*\.cpp$'
```

`-DHGS_CHECK_MOVES=ON` makes the local search verify the pricing of every move it applies against a recomputation of the cost: slow, but the first thing to try after changing how moves are priced.

### Continuous integration

The Test workflow on GitHub runs, for every push to `main` and every pull request:

- the hooks of `.pre-commit-config.yaml` except Pyrefly, which needs the compiled extension, and the [REUSE](https://reuse.software/) compliance check;
- the Python tests, on the package installed from the sdist, on Linux, Windows and macOS;
- the C++ tests on the same platforms;
- the C++ lint build above, with GCC and clang-tidy, followed by the Python extension;
- the documentation, with warnings as errors.

### Project-specific details

- Ruff uses single-quoted strings and an 88-column line length. Pyrefly targets the oldest supported Python, with its `basic` preset.
- Prefer a narrow, explained suppression when a checker is wrong (`# noqa: <code>` or `// NOLINT(<check>)`, with the reason) instead of loosening the project-wide configuration.
- Every file states its copyright and license in [SPDX](https://spdx.dev/) form: a new source file starts with the `SPDX-FileCopyrightText` and `SPDX-License-Identifier` lines of its neighbors, and a file that cannot carry them is covered by `REUSE.toml`. `reuse lint` checks them.
- Solves with `n_threads=1` are deterministic for a given seed on a given platform; results may differ between platforms and compilers. Threaded solves depend on thread scheduling.

## Documentation

The documentation in `docs/` is built with Sphinx and published at [hgszerox.readthedocs.io](https://hgszerox.readthedocs.io). Its pages include the sections of `README.md` between `<!-- docs-... -->` markers, and the Python API comes from the docstrings, so most changes to the documentation are made there. To build it as Read the Docs does, with warnings as errors (the `docs` dependency group has what it needs):

```sh
python -m sphinx -W --keep-going -b html docs docs/_build/html
```

## Benchmarks

Changes to the search are judged by their effect on the quality of solutions, which the tests do not measure. `python -m benchmarks` provides a shared harness for two suites: `detoured` (default), which measures the detoured length OptiWindNet delivers on hundreds of instances against the best known solutions, and `sites`, a quick check on the six test sites of `tests/instances` without OptiWindNet; see `benchmarks/README.md` for their requirements and workflow. A few sites or a run without detours say little about a build in general.

## Making a reviewable contribution

Focused changes are generally easier to review, though related cleanup is welcome when its connection to the contribution is explained.

Where practical, add focused tests for changed behavior or bug fixes, in Python, C++, or both. Update the README and docstrings when users would interact with the change differently.

A few areas deserve additional context in the pull request:

- Changes to the search (moves, crossover, population management, penalties, stopping): include the benchmark results, with the commands that produced them.
- Changes to the public APIs, `hgszerox.solve()` and its results or the C++ `Solve.h`, should describe the effect on OptiWindNet, which calls them.
- `tests/instances` holds OptiWindNet sites exported by `tests/instances/export.py`, and `benchmarks/data` the instances and best known solutions of the benchmarks. For changes there, explain how the new data was produced.
