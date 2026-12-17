# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Detoured benchmark suite using OptiWindNet's HGSzeroX wrapper and PathFinder.

See benchmarks/README.md.
"""

import argparse
import inspect
import json
import math
import os
import sys
import time
from functools import cache
from typing import Any

import polars as pl

from .suite import DATA, Suite

INSTANCES = DATA / 'detoured_instances.parquet'
BEST_KNOWN = DATA / 'detoured_best_known.parquet'
KEY = ('digest', 'kind', 'capacity')
KINDS = ('radial', 'ringed', 'multiroot', 'multiroot_ringed')
RINGED_KINDS = ('ringed', 'multiroot_ringed')
OPTIWINDNET_ENV = 'OPTIWINDNET_PATH'
GRAPHDB_ENV = 'OPTIWINDNET_GRAPHDB'

GRAPHDB: str | None = None

_FOOTNOTE = (
    '  at best: share of runs that delivered the best known length;\n'
    '  entry>0: share whose delivered entry is not the shortest;\n'
    '  pool gain: % of length saved by detouring the pool instead of the shortest\n'
    '  entry; exhausted: the pool was full and every entry was measured without\n'
    '  reaching one longer than the best detoured length, so a longer solution\n'
    '  left out of the pool might have been delivered'
)


def use_optiwindnet(path: str | None) -> None:
    """Put an OptiWindNet checkout, if given, first on the module path."""
    if path and path not in sys.path:
        sys.path.insert(0, path)


def site_of(name: str) -> str:
    """Base site of a graphdb nodeset name ('!Lincs!<hash>' -> 'Lincs')."""
    return name.split('!')[1] if name.startswith('!') else name


def add_environment_args(
    parser: argparse.ArgumentParser, *, graphdb_required: bool = False
) -> None:
    parser.add_argument(
        '--optiwindnet',
        default=os.environ.get(OPTIWINDNET_ENV),
        help='OptiWindNet checkout with the HGSzeroX wrapper '
        f'(default: ${OPTIWINDNET_ENV})',
    )
    parser.add_argument(
        '--graphdb',
        default=os.environ.get(GRAPHDB_ENV),
        required=graphdb_required and GRAPHDB_ENV not in os.environ,
        help=f"OptiWindNet's graph database, only read (default: ${GRAPHDB_ENV})",
    )


def _add_run_args(parser: argparse.ArgumentParser) -> None:
    add_environment_args(parser)
    parser.add_argument(
        '--instances', default=str(INSTANCES), help='detoured instances (tracked)'
    )


def _load_instances(args: argparse.Namespace) -> list[dict[str, Any]]:
    use_optiwindnet(args.optiwindnet)
    return pl.read_parquet(args.instances).to_dicts()


def _worker_initargs(
    build_path: str, env: dict[str, str], args: argparse.Namespace
) -> tuple[Any, ...]:
    graphdb = os.path.abspath(args.graphdb) if args.graphdb else None
    optiwindnet = os.path.abspath(args.optiwindnet) if args.optiwindnet else None
    return (build_path, env, graphdb, optiwindnet)


def init_worker(
    build: str, env: dict[str, str], graphdb: str | None, optiwindnet: str | None
) -> None:
    """Runs first in a worker: puts the build first on the module path."""
    sys.path.insert(0, build)
    use_optiwindnet(optiwindnet)
    os.environ.update(env)
    global GRAPHDB
    GRAPHDB = graphdb


@cache
def _repository():
    from optiwindnet.importer import load_repository

    return load_repository(read_powers=False)  # unit inflows, as graphdb's nodesets


@cache
def _location(source: str, key: str):
    """Planar embedding and available links of an instance's location."""
    from optiwindnet.mesh import make_planar_embedding

    if source == 'repository':
        L = getattr(_repository(), key)
    else:
        from optiwindnet.db import L_from_nodeset, NodeSet, database_connection

        if GRAPHDB is None:
            raise ValueError('graphdb instances need --graphdb')
        with database_connection(GRAPHDB, read_only=True):
            L = L_from_nodeset(NodeSet.get(NodeSet.digest == bytes.fromhex(key)))
    return make_planar_embedding(L)


def solve_one(task: dict[str, Any]) -> dict[str, Any]:
    """Solve one instance and detour its pool as OptiWindNet's best_routeset does."""
    import optiwindnet
    from optiwindnet.constraints import NetworkConstraints
    from optiwindnet.converting import G_from_S
    from optiwindnet.metaheuristics.hgszerox import HGSzeroX
    from optiwindnet.pathfinding_numba import NumbaPathFinder

    import hgszerox

    source = task.get('source') or 'graphdb'
    P, A = _location(
        source, task['handle'] if source == 'repository' else task['digest']
    )
    constraints = NetworkConstraints(
        capacity=task['capacity'],
        topology='ringed' if task['kind'] in RINGED_KINDS else 'radial',
        max_feeders=task['max_feeders'],
    )
    row: dict[str, Any] = dict(task, feasible=False, solution={})
    search = HGSzeroX(P, A, constraints)
    # the wrapper names some options as arguments and takes the others in `options`
    options = json.loads(task['options'])
    named = inspect.signature(search.solve).parameters
    kwargs = {k: v for k, v in options.items() if k in named}
    others = {k: v for k, v in options.items() if k not in named}
    if others:
        kwargs['options'] = others
    try:
        info = search.solve(
            time_limit=task['limit'],
            seed=task['seed'] + task['seed_offset'],
            n_threads=task['threads'],
            **kwargs,
        )
    except ValueError as exc:  # no feasible solution
        return dict(row, error=str(exc))
    pool = search.pool
    start = time.perf_counter()
    pf = NumbaPathFinder(None, planar=P, A=A, constraints=search.bounds)
    best = math.inf
    best_entry = -1
    first = math.nan  # detoured length of the shortest entry
    measured = 0
    stopped = False
    G_best = None
    for k in range(len(pool)):
        if pool[k].length >= best:
            stopped = True
            break
        S = search.pool_topology(k)
        length, tentative = pf.measure_detours(G_from_S(S, A))
        measured += 1
        if tentative:  # a feeder link without a non-crossing path: unusable
            continue
        if k == 0:
            first = length
        if length < best:
            best, best_entry = length, k
            G_best = pf.create_detours()
    solution: dict[str, Any] = {}
    if G_best is not None:
        solution = {
            'solution_length': pool[best_entry].length,
            'linkbits': bytes(pool[best_entry].linkbits),
            'D': int(G_best.graph.get('D', 0)),
            'hgszerox_version': hgszerox.__version__,
            'optiwindnet_version': getattr(optiwindnet, '__version__', None),
        }
    return dict(
        row,
        solution=solution,
        feasible=True,
        length=pool[0].length,
        detoured_length=best if best_entry >= 0 else math.nan,
        detoured_first=first,
        entry=best_entry,
        measured=measured,
        stopped=stopped,
        pool=len(pool),
        pool_span=pool[len(pool) - 1].length / pool[0].length - 1,
        iterations=info.iterations,
        # the population size autotune chose and the iterations it expected the budget
        # to allow (the wrapper keeps hgszerox's Solution, without passing these on)
        tuning=getattr(search._solution, 'tuning', None),
        tuning_iterations=getattr(search._solution, 'tuning_iterations', None),
        restarts=info.restarts,
        termination=info.termination,
        solve_seconds=info.runtime,
        # when the shortest solution was found (the delivered entry may have been found
        # at another time)
        solution_time=info.solution_time,
        solution_restart=info.solution_restart,
        solution_iteration=info.solution_iteration,
        detour_seconds=time.perf_counter() - start,
    )


def _prepare_task(task: dict[str, Any], options: dict[str, Any]) -> dict[str, Any]:
    return dict(task, pool_size=options.get('pool_size', 65))


def _extra_summary(
    df: pl.DataFrame,
) -> tuple[pl.DataFrame, list[pl.Expr], str]:
    df = df.with_columns(
        pool_gain=100 * (1 - pl.col('detoured_length') / pl.col('detoured_first')),
        exhausted=(~pl.col('stopped')) & (pl.col('pool') >= pl.col('pool_size')),
    )
    aggs = [
        (pl.col('entry') > 0).mean().round(3).alias('entry>0'),
        pl.col('pool_gain').mean().round(4).alias('pool gain'),
        pl.col('exhausted').mean().round(3).alias('exhausted'),
        (100 * pl.col('pool_span')).median().round(2).alias('span med'),
    ]
    return df, aggs, _FOOTNOTE


SUITE = Suite(
    name='detoured',
    key=KEY,
    metric='detoured_length',
    metric_label='detoured length',
    kinds=KINDS,
    default_seeds=3,
    default_limits='0.4,2',
    best_known=BEST_KNOWN,
    add_run_args=_add_run_args,
    load_instances=_load_instances,
    worker_init=init_worker,
    worker_initargs=_worker_initargs,
    solve_one=solve_one,
    prepare_task=_prepare_task,
    extra_summary=_extra_summary,
    legacy_metric='detoured',
)
