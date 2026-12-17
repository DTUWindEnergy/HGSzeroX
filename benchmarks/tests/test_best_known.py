# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Tests for benchmarks.best_known."""

import math

import polars as pl

from benchmarks import best_known

KEY = ('site', 'kind', 'capacity')
METRIC = 'length'


def _row(site, kind, cap, length, build='a', linkbits=b'\x01\x02'):
    return {
        'site': site,
        'kind': kind,
        'capacity': cap,
        'length': length,
        'build': build,
        'linkbits': linkbits,
    }


def test_merge_keeps_only_strict_improvements_and_earlier_ties(tmp_path):
    path = tmp_path / 'best_known.parquet'
    first = [
        _row('london', 'radial', 6, 100.0, build='first', linkbits=b'\xaa'),
        _row('london', 'ringed', 6, 95.0, build='first', linkbits=b'\xbb'),
    ]
    assert best_known.merge(path, first, key=KEY, metric=METRIC) == 2

    # Equal length keeps the earlier credit; worse length is ignored; shorter wins.
    second = [
        _row('london', 'radial', 6, 100.0, build='tie', linkbits=b'\xcc'),
        _row('london', 'ringed', 6, 96.0, build='worse', linkbits=b'\xdd'),
        _row('morayeast', 'radial', 8, 200.0, build='second', linkbits=b'\xee'),
    ]
    assert best_known.merge(path, second, key=KEY, metric=METRIC) == 1

    df = best_known.read(path)
    assert df is not None
    assert df.schema['linkbits'] == pl.Binary
    by_key = {
        (r['site'], r['kind'], r['capacity']): r for r in df.iter_rows(named=True)
    }
    assert by_key[('london', 'radial', 6)]['build'] == 'first'
    assert by_key[('london', 'radial', 6)]['linkbits'] == b'\xaa'
    assert by_key[('london', 'ringed', 6)]['length'] == 95.0
    assert by_key[('morayeast', 'radial', 8)]['build'] == 'second'

    # Strictly shorter overwrites.
    third = [_row('london', 'radial', 6, 99.5, build='third', linkbits=b'\xff')]
    assert best_known.merge(path, third, key=KEY, metric=METRIC) == 1
    df = best_known.read(path)
    assert df is not None
    row = df.filter(
        (pl.col('site') == 'london') & (pl.col('kind') == 'radial')
    ).to_dicts()[0]
    assert row['build'] == 'third'
    assert row['length'] == 99.5
    assert row['linkbits'] == b'\xff'


def test_merge_ignores_non_finite_and_does_not_rewrite_without_improvement(tmp_path):
    path = tmp_path / 'best_known.parquet'
    assert (
        best_known.merge(
            path,
            [
                _row('london', 'radial', 6, math.nan),
                _row('london', 'radial', 6, math.inf),
                _row('london', 'radial', 6, None),
            ],
            key=KEY,
            metric=METRIC,
        )
        == 0
    )
    assert not path.exists()

    assert (
        best_known.merge(
            path, [_row('london', 'radial', 6, 100.0)], key=KEY, metric=METRIC
        )
        == 1
    )
    mtime = path.stat().st_mtime_ns
    assert (
        best_known.merge(
            path, [_row('london', 'radial', 6, 100.0)], key=KEY, metric=METRIC
        )
        == 0
    )
    assert path.stat().st_mtime_ns == mtime


def test_from_runs_builds_candidates_with_binary_linkbits():
    row = {
        'site': 'london',
        'kind': 'radial',
        'capacity': 6,
        'length': 99.0,
        'build': 'new',
        'seed': 1,
        'seed_offset': 0,
        'limit': 0.2,
        'threads': 1,
        'options': '{}',
        'iterations': 500,
        'restarts': 1,
        'termination': 'time',
        'solve_seconds': 0.2,
    }
    sol = {'linkbits': b'\x0f\xf0', 'hgszerox_version': '0.1.0'}
    out = best_known.from_runs(
        [(row, sol), (row, {})], 'results.parquet', key=KEY, metric=METRIC
    )
    assert len(out) == 1
    assert out[0]['linkbits'] == b'\x0f\xf0'
    assert out[0]['source'] == 'benchmark'
    assert out[0]['results_file'] == 'results.parquet'
    assert out[0]['length'] == 99.0
