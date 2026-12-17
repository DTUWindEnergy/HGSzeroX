# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Test-sites benchmark suite (tests/instances via hgszerox.solve, no OptiWindNet).

See benchmarks/README.md.
"""

import argparse
import json
import math
import os
import sys
from typing import Any

from tests.instances import MANIFEST
from tests.instances import load as load_site

from .suite import DATA, Suite

BEST_KNOWN = DATA / 'sites_best_known.parquet'
KEY = ('site', 'kind', 'capacity')
KINDS = ('radial', 'ringed')
SITES = ('london', 'morayeast', 'walneyext', 'triborkum', 'cazzaro_2022', 'neart')
INFLOW_SITES = frozenset({'walneyext', 'triborkum'})
DEFAULT_CAPACITIES = '6,8,10'


def _add_run_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        '--sites',
        default=','.join(SITES),
        help='comma-separated test sites, among '
        + ','.join(SITES)
        + ' (all by default; fewer only for smoke tests)',
    )
    parser.add_argument(
        '--capacities',
        default=DEFAULT_CAPACITIES,
        help='capacities of the sites with unit inflows, comma-separated',
    )


def _load_instances(args: argparse.Namespace) -> list[dict[str, Any]]:
    sites = args.sites.split(',')
    unknown = set(sites) - set(SITES)
    if unknown:
        sys.exit(f'Unknown sites {sorted(unknown)}; choose from {", ".join(SITES)}')
    capacities = [int(x) for x in args.capacities.split(',')]
    instances: list[dict[str, Any]] = []
    for site in sites:
        site_caps = [MANIFEST[site]['capacity']] if site in INFLOW_SITES else capacities
        for kind in KINDS:
            for cap in site_caps:
                instances.append({'site': site, 'kind': kind, 'capacity': cap})
    return instances


def _worker_initargs(
    build_path: str, env: dict[str, str], args: argparse.Namespace
) -> tuple[Any, ...]:
    del args
    return (build_path, env)


def init_worker(build: str, env: dict[str, str]) -> None:
    """Runs first in a worker: puts the build first on the module path."""
    sys.path.insert(0, build)
    os.environ.update(env)


def solve_one(task: dict[str, Any]) -> dict[str, Any]:
    """Solve one test-site configuration with hgszerox.solve."""
    import hgszerox

    problem = load_site(task['site'])
    if 'inflow' not in problem:
        problem['capacity'] = task['capacity']
    sol = hgszerox.solve(
        **problem,
        topology=task['kind'],
        time_limit=task['limit'],
        seed=task['seed'] + task['seed_offset'],
        n_threads=task['threads'],
        **json.loads(task['options']),
    )
    solution: dict[str, Any] = {}
    if sol.feasible and sol.linkbits is not None:
        solution = {
            'linkbits': bytes(sol.linkbits),
            'hgszerox_version': hgszerox.__version__,
        }
    return dict(
        task,
        solution=solution,
        feasible=sol.feasible,
        length=sol.length if sol.feasible else math.nan,
        iterations=sol.iterations,
        restarts=sol.n_restarts,
        termination=sol.termination,
        solve_seconds=sol.time,
        solution_time=sol.discovery_time,
        solution_restart=sol.discovery_restart,
        solution_iteration=sol.discovery_iter,
    )


SUITE = Suite(
    name='sites',
    key=KEY,
    metric='length',
    metric_label='length',
    kinds=KINDS,
    default_seeds=5,
    default_limits='0.05,0.1,0.2,0.4',
    best_known=BEST_KNOWN,
    add_run_args=_add_run_args,
    load_instances=_load_instances,
    worker_init=init_worker,
    worker_initargs=_worker_initargs,
    solve_one=solve_one,
)
