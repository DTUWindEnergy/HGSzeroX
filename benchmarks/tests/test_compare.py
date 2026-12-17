# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Tests for benchmarks.compare."""

from pathlib import Path

import polars as pl
import pytest

from benchmarks.compare import summarize
from benchmarks.suite import Suite


def _suite(legacy_metric=None) -> Suite:
    return Suite(
        name='test',
        key=('site', 'kind', 'capacity'),
        metric='detoured_length',
        metric_label='detoured length',
        kinds=('radial',),
        default_seeds=2,
        default_limits='1.0',
        best_known=Path('unused.parquet'),
        add_run_args=lambda p: None,
        load_instances=lambda args: [],
        worker_init=lambda *a: None,
        worker_initargs=lambda path, env, args: (),
        solve_one=lambda task: task,
        legacy_metric=legacy_metric,
    )


def test_summarize_averages_seeds_per_instance_before_pairing():
    # Two instances, two seeds each. Build 'new' is 1% better than 'head' on site A
    # (mean over seeds) and 3% better on site B -> mean diff = -2.0%, stderr = 1.0%,
    # instances = 2 (NOT 4).
    rows = [
        # site A (best known = 100)
        ('head', 'A', 'radial', 6, 1, 1.0, True, 102.0, 100),
        ('head', 'A', 'radial', 6, 2, 1.0, True, 104.0, 100),
        ('new', 'A', 'radial', 6, 1, 1.0, True, 101.0, 100),
        ('new', 'A', 'radial', 6, 2, 1.0, True, 103.0, 100),
        # site B (best known = 200)
        ('head', 'B', 'radial', 6, 1, 1.0, True, 208.0, 200),
        ('head', 'B', 'radial', 6, 2, 1.0, True, 208.0, 200),
        ('new', 'B', 'radial', 6, 1, 1.0, True, 202.0, 200),
        ('new', 'B', 'radial', 6, 2, 1.0, True, 202.0, 200),
    ]
    df = pl.DataFrame(
        rows,
        schema=[
            'build',
            'site',
            'kind',
            'capacity',
            'seed',
            'limit',
            'feasible',
            'detoured_length',
            'iterations',
        ],
        orient='row',
    )
    known = pl.DataFrame(
        [('A', 'radial', 6, 100.0), ('B', 'radial', 6, 200.0)],
        schema=['site', 'kind', 'capacity', 'detoured_length'],
        orient='row',
    )
    comp = summarize(df, known, _suite(), baseline='head')
    assert comp.paired_overall is not None
    paired = comp.paired_overall.to_dicts()[0]
    assert paired['instances'] == 2
    assert paired['better'] == 2
    assert paired['worse'] == 0
    assert paired['mean diff'] == pytest.approx(-2.0)
    assert paired['stderr'] == pytest.approx(1.0)


def test_summarize_supports_legacy_metric_column():
    df = pl.DataFrame(
        [('head', 'A', 'radial', 6, 1, 1.0, True, 101.0, 50)],
        schema=[
            'build',
            'site',
            'kind',
            'capacity',
            'seed',
            'limit',
            'feasible',
            'detoured',
            'iterations',
        ],
        orient='row',
    )
    known = pl.DataFrame(
        [('A', 'radial', 6, 100.0)],
        schema=['site', 'kind', 'capacity', 'detoured_length'],
        orient='row',
    )
    comp = summarize(df, known, _suite(legacy_metric='detoured'))
    row = comp.summary.to_dicts()[0]
    assert row['gap mean'] == pytest.approx(1.0)
