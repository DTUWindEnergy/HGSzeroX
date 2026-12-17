# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""CLI for HGSzeroX benchmarks (see benchmarks/README.md)."""

import argparse
import os
import sys

from .detoured import BEST_KNOWN as DETOURED_BEST_KNOWN
from .detoured import INSTANCES as DETOURED_INSTANCES
from .detoured import add_environment_args
from .suite import DEFAULT_SUITE, SUITE_NAMES, get_suite


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog='python -m benchmarks',
        description='HGSzeroX benchmarks (see benchmarks/README.md).',
    )
    sub = parser.add_subparsers(dest='command', required=True)

    p = sub.add_parser('build', help='make a build directory to benchmark')
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument('--ref', help='git revision to build')
    source.add_argument(
        '--worktree', action='store_true', help='build the working tree as it is'
    )
    p.add_argument('--out', required=True, help='directory of the build (new)')
    p.add_argument(
        '--jobs', type=int, default=os.cpu_count() or 1, help='compilation jobs'
    )

    p = sub.add_parser(
        'run', help='run builds over a suite, updating its best known solutions'
    )
    p.add_argument(
        '--suite',
        choices=SUITE_NAMES,
        default=DEFAULT_SUITE,
        help=f'benchmark suite (default: {DEFAULT_SUITE})',
    )
    p.add_argument(
        '--build',
        action='append',
        required=True,
        metavar='NAME[@OFFSET]=DIR',
        help='build directory (see build), with an optional seed offset',
    )
    p.add_argument(
        '--env',
        action='append',
        metavar='NAME:KEY=VALUE',
        help='environment variable of a build',
    )
    p.add_argument(
        '--option',
        action='append',
        metavar='NAME:KEY=JSON',
        help='solver option for a build (e.g. pool_size)',
    )
    p.add_argument(
        '--out',
        help='results parquet file '
        '(default: artifacts/benchmarks/<suite>_<time>.parquet)',
    )
    p.add_argument(
        '--best-known', help='best known solutions file (default: suite reference)'
    )
    p.add_argument('--kinds', help='comma-separated subset of suite kinds')
    p.add_argument('--seeds', type=int, help='seeds per instance (default: suite)')
    p.add_argument(
        '--limits',
        help='comma-separated active-time limits in seconds (default: suite)',
    )
    p.add_argument('--threads', type=int, default=1, help='threads per solve')
    p.add_argument(
        '--jobs',
        type=int,
        help='concurrent solves (default: physical cores / threads)',
    )
    p.add_argument('--shuffle-seed', type=int, default=0)
    for name in SUITE_NAMES:
        get_suite(name).add_run_args(p)

    p = sub.add_parser(
        'compare',
        help='compare the builds of a results file against the best known solutions',
    )
    p.add_argument('results')
    p.add_argument(
        '--suite',
        choices=SUITE_NAMES,
        help='benchmark suite (default: from results file, or detoured)',
    )
    p.add_argument('--baseline', help='build the others are paired with')
    p.add_argument('--best-known', help='best known solutions file (default: suite)')

    p = sub.add_parser(
        'sample',
        help="pick the detoured instances anew and record graphdb's references",
    )
    add_environment_args(p, graphdb_required=True)
    p.add_argument('--out', default=str(DETOURED_INSTANCES))
    p.add_argument('--best-known', default=str(DETOURED_BEST_KNOWN))
    p.add_argument('--radial', type=int, default=120, help='radial instances')
    p.add_argument('--ringed', type=int, default=40, help='ringed instances')
    p.add_argument(
        '--multiroot',
        type=int,
        default=1000,
        help='multi-root locations and capacities (all)',
    )
    p.add_argument(
        '--t-bands',
        default='50,100,150',
        help='lower bounds of the T bands, the last one open',
    )
    p.add_argument('--min-terminals', type=int, default=50)
    p.add_argument('--min-capacity', type=int, default=5)
    p.add_argument(
        '--min-runtime', type=float, default=3600.0, help='seconds of the MILP run'
    )
    p.add_argument(
        '--per-site',
        type=int,
        default=3,
        help='instances of a site and kind at most (0: no limit)',
    )
    p.add_argument('--multiroot-capacities', default='5-12')
    p.add_argument(
        '--multiroot-exclude',
        default='neart,moraywest,revolution,yunlin',
        help='repository handles left out of the multi-root instances (too easy)',
    )
    p.add_argument('--seed', type=int, default=0)

    return parser


def main(argv: list[str] | None = None) -> None:
    args = _build_parser().parse_args(argv)
    if args.command == 'build':
        from .build import build

        build(args)
    elif args.command == 'run':
        from .run import run

        run(get_suite(args.suite), args)
    elif args.command == 'compare':
        from .compare import compare

        compare(args)
    elif args.command == 'sample':
        from .sample import sample

        sample(args)
    else:
        sys.exit(f'Unknown command {args.command!r}')


if __name__ == '__main__':
    main()
