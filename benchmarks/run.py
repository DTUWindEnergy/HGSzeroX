# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Shared benchmark runner (see benchmarks/README.md)."""

import json
import math
import multiprocessing
import os
import random
import sys
import time
from collections.abc import Sequence
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import polars as pl

from . import best_known
from .suite import REPO, Suite


@dataclass
class BuildSpec:
    """One build to benchmark, with its seed offset, environment and solver options."""

    name: str
    path: str
    seed_offset: int = 0
    env: dict[str, str] = field(default_factory=dict)
    options: dict[str, Any] = field(default_factory=dict)


def physical_cores() -> int:
    try:
        import psutil

        return psutil.cpu_count(logical=False) or 1
    except ImportError:
        return max(1, (os.cpu_count() or 2) // 2)


def default_jobs(threads: int, jobs: int | None = None) -> int:
    return jobs if jobs is not None else max(1, physical_cores() // threads)


def default_out(suite_name: str) -> Path:
    stamp = time.strftime('%Y%m%d_%H%M%S', time.localtime())
    return REPO / 'artifacts' / 'benchmarks' / f'{suite_name}_{stamp}.parquet'


def parse_builds(
    build_specs: Sequence[str],
    env_specs: Sequence[str] | None = None,
    option_specs: Sequence[str] | None = None,
    *,
    check_package: bool = True,
) -> dict[str, BuildSpec]:
    """Parse ``--build``, ``--env`` and ``--option`` specifications."""
    builds: dict[str, BuildSpec] = {}
    for spec in build_specs:
        if '=' not in spec:
            raise ValueError(f'Invalid build spec {spec!r}; expected NAME[@OFFSET]=DIR')
        label, path = spec.split('=', 1)
        name, _, offset = label.partition('@')
        if not name:
            raise ValueError(f'Missing build name in {spec!r}')
        if name in builds:
            raise ValueError(f'Duplicate build name {name!r}')
        abs_path = os.path.abspath(path)
        if check_package and not os.path.isdir(os.path.join(abs_path, 'hgszerox')):
            raise ValueError(
                f'Build {name}: {path} holds no hgszerox package '
                '(see the build command)'
            )
        builds[name] = BuildSpec(name, abs_path, int(offset or 0))
    for spec in env_specs or ():
        name, sep, assignment = spec.partition(':')
        key, eq, value = assignment.partition('=')
        if not sep or not eq or not key:
            raise ValueError(f'Invalid env spec {spec!r}; expected NAME:KEY=VALUE')
        if name not in builds:
            raise ValueError(f'Unknown build {name!r} in --env {spec!r}')
        builds[name].env[key] = value
    for spec in option_specs or ():
        name, sep, assignment = spec.partition(':')
        key, eq, value = assignment.partition('=')
        if not sep or not eq or not key:
            raise ValueError(f'Invalid option spec {spec!r}; expected NAME:KEY=JSON')
        if name not in builds:
            raise ValueError(f'Unknown build {name!r} in --option {spec!r}')
        builds[name].options[key] = json.loads(value)
    return builds


def build_tasks(
    suite: Suite,
    instances: Sequence[dict[str, Any]],
    builds: dict[str, BuildSpec],
    *,
    seeds: int,
    limits: Sequence[float],
    threads: int,
    shuffle_seed: int,
) -> list[dict[str, Any]]:
    """Build the shuffled Cartesian product of instances, builds, seeds and limits."""
    tasks: list[dict[str, Any]] = []
    for inst in instances:
        for spec in builds.values():
            for seed in range(1, seeds + 1):
                for limit in limits:
                    task: dict[str, Any] = dict(
                        inst,
                        suite=suite.name,
                        build=spec.name,
                        seed=seed,
                        seed_offset=spec.seed_offset,
                        limit=limit,
                        threads=threads,
                        options=json.dumps(spec.options),
                    )
                    if suite.prepare_task is not None:
                        task = suite.prepare_task(task, spec.options)
                    tasks.append(task)
    random.Random(shuffle_seed).shuffle(tasks)
    return tasks


def run(suite: Suite, args) -> None:
    jobs = default_jobs(args.threads, args.jobs)
    try:
        builds = parse_builds(args.build, args.env, args.option)
    except ValueError as exc:
        sys.exit(str(exc))
    instances = suite.load_instances(args)
    if args.kinds:
        wanted = set(args.kinds.split(','))
        unknown = wanted - set(suite.kinds)
        if unknown:
            sys.exit(
                f'Unknown kinds {sorted(unknown)} for suite {suite.name}; '
                f'choose from {", ".join(suite.kinds)}'
            )
        instances = [inst for inst in instances if inst['kind'] in wanted]
    if not instances:
        sys.exit('No instances selected')
    seeds = args.seeds if args.seeds is not None else suite.default_seeds
    limits_str = args.limits if args.limits is not None else suite.default_limits
    limits = [float(x) for x in limits_str.split(',')]
    tasks = build_tasks(
        suite,
        instances,
        builds,
        seeds=seeds,
        limits=limits,
        threads=args.threads,
        shuffle_seed=args.shuffle_seed,
    )
    out = Path(args.out) if args.out else default_out(suite.name)
    out.parent.mkdir(parents=True, exist_ok=True)
    best_known_path = args.best_known or str(suite.best_known)
    total = len(instances) * len(builds) * seeds * sum(limits) * args.threads
    print(
        f'{len(tasks)} runs ({len(instances)} instances, suite {suite.name}), '
        f'{total / 3600:.2f} CPU-hours of search over {jobs} jobs',
        file=sys.stderr,
    )

    # Exactly `jobs` solves in flight across all builds, taken in the order of the
    # shuffled tasks, so that the machine carries the same load throughout and the
    # builds share it alike. A build's workers are capped at twice its share of the
    # jobs, which bounds their number (and memory) while letting a build run ahead for a
    # while.
    cap = min(jobs, max(1, math.ceil(2 * jobs / len(builds))))
    ctx = multiprocessing.get_context('spawn')
    pools = {
        name: ProcessPoolExecutor(
            cap,
            mp_context=ctx,
            initializer=suite.worker_init,
            initargs=suite.worker_initargs(spec.path, spec.env, args),
        )
        for name, spec in builds.items()
    }
    remaining = list(tasks)
    in_flight = dict.fromkeys(builds, 0)
    results_file = out.name
    rows: list[dict[str, Any]] = []
    solutions: list[tuple[dict[str, Any], dict[str, Any]]] = []
    pending = set()
    improved = 0

    def dispatch() -> None:
        while len(pending) < jobs:
            i = next(
                (i for i, t in enumerate(remaining) if in_flight[t['build']] < cap),
                None,
            )
            if i is None:
                return
            task = remaining.pop(i)
            in_flight[task['build']] += 1
            pending.add(pools[task['build']].submit(suite.solve_one, task))

    def checkpoint() -> None:
        nonlocal improved
        if not rows:
            return
        pl.DataFrame(rows, infer_schema_length=None).write_parquet(out)
        improved += best_known.merge(
            best_known_path,
            best_known.from_runs(
                solutions, results_file, key=suite.key, metric=suite.metric
            ),
            key=suite.key,
            metric=suite.metric,
        )
        solutions.clear()

    try:
        dispatch()
        while pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                row = future.result()
                in_flight[row['build']] -= 1
                solutions.append((row, row.pop('solution', {})))
                rows.append(row)
                if len(rows) % 100 == 0:
                    print(
                        f'{len(rows)}/{len(tasks)}, '
                        f'{improved} best known solutions improved',
                        file=sys.stderr,
                    )
                    checkpoint()
            dispatch()
    finally:
        for p in pools.values():
            p.shutdown(cancel_futures=True)
    checkpoint()
    print(
        f'Wrote {out}; {improved} best known solutions improved in {best_known_path}',
        file=sys.stderr,
    )
