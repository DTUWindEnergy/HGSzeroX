# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Tests for benchmarks.run."""

from pathlib import Path

import pytest

from benchmarks import run as bench_run
from benchmarks.suite import Suite


def _dummy_suite() -> Suite:
    return Suite(
        name='dummy',
        key=('site', 'kind', 'capacity'),
        metric='length',
        metric_label='length',
        kinds=('radial', 'ringed'),
        default_seeds=2,
        default_limits='0.1',
        best_known=Path('unused.parquet'),
        add_run_args=lambda p: None,
        load_instances=lambda args: [],
        worker_init=lambda *a: None,
        worker_initargs=lambda path, env, args: (),
        solve_one=lambda task: task,
        prepare_task=lambda task, opts: dict(task, pool_size=opts.get('pool_size', 65)),
    )


def test_parse_builds_with_offset_env_and_options(tmp_path):
    b1 = tmp_path / 'b1'
    b2 = tmp_path / 'b2'
    (b1 / 'hgszerox').mkdir(parents=True)
    (b2 / 'hgszerox').mkdir(parents=True)
    builds = bench_run.parse_builds(
        [f'head={b1}', f'noise@1000={b1}', f'new={b2}'],
        env_specs=['new:FOO=bar=baz'],
        option_specs=['new:pool_size=128', 'head:subpop_size=45'],
    )
    assert builds['head'].seed_offset == 0
    assert builds['noise'].seed_offset == 1000
    assert builds['new'].env == {'FOO': 'bar=baz'}
    assert builds['new'].options == {'pool_size': 128}
    assert builds['head'].options == {'subpop_size': 45}


def test_parse_builds_errors(tmp_path):
    empty = tmp_path / 'empty'
    empty.mkdir()
    with pytest.raises(ValueError, match='holds no hgszerox package'):
        bench_run.parse_builds([f'head={empty}'])
    (empty / 'hgszerox').mkdir()
    with pytest.raises(ValueError, match='Duplicate build name'):
        bench_run.parse_builds([f'head={empty}', f'head={empty}'])
    with pytest.raises(ValueError, match='Unknown build'):
        bench_run.parse_builds([f'head={empty}'], env_specs=['other:A=1'])
    with pytest.raises(ValueError, match='Unknown build'):
        bench_run.parse_builds([f'head={empty}'], option_specs=['other:pool_size=32'])


def test_build_tasks_product_and_deterministic_shuffle(tmp_path):
    suite = _dummy_suite()
    builds = bench_run.parse_builds(
        ['a=/tmp/a', 'b@100=/tmp/b'],
        option_specs=['b:pool_size=32'],
        check_package=False,
    )
    instances = [
        {'site': 'london', 'kind': 'radial', 'capacity': 6},
        {'site': 'london', 'kind': 'ringed', 'capacity': 6},
    ]
    t1 = bench_run.build_tasks(
        suite, instances, builds, seeds=2, limits=[0.1, 0.2], threads=1, shuffle_seed=7
    )
    t2 = bench_run.build_tasks(
        suite, instances, builds, seeds=2, limits=[0.1, 0.2], threads=1, shuffle_seed=7
    )
    assert len(t1) == 2 * 2 * 2 * 2
    assert t1 == t2
    assert all(t['suite'] == 'dummy' for t in t1)
    assert {t['pool_size'] for t in t1 if t['build'] == 'a'} == {65}
    assert {t['pool_size'] for t in t1 if t['build'] == 'b'} == {32}


def test_default_jobs_respects_physical_cores(monkeypatch):
    monkeypatch.setattr(bench_run, 'physical_cores', lambda: 8)
    assert bench_run.default_jobs(threads=1) == 8
    assert bench_run.default_jobs(threads=2) == 4
    assert bench_run.default_jobs(threads=16) == 1
    assert bench_run.default_jobs(threads=1, jobs=3) == 3
