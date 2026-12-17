# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Locked atomic merge of best-known benchmark solutions (see benchmarks/README.md)."""

import contextlib
import math
import os
import time
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import polars as pl

PROVENANCE = (
    'build',
    'seed',
    'seed_offset',
    'limit',
    'threads',
    'options',
    'iterations',
    'restarts',
    'termination',
    'solve_seconds',
    'solution_time',
    'solution_restart',
    'solution_iteration',
)


@contextlib.contextmanager
def locked(path: str | Path):
    try:
        import fcntl
    except ImportError:  # not POSIX: no lock
        yield
        return
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(f'{path}.lock', 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock, fcntl.LOCK_UN)


def read(path: str | Path) -> pl.DataFrame | None:
    return pl.read_parquet(path) if os.path.exists(path) else None


def merge(
    path: str | Path,
    rows: Sequence[dict[str, Any]],
    *,
    key: Sequence[str],
    metric: str,
) -> int:
    """Merge candidate rows into the best-known parquet file.

    Returns the number of instances improved. Of two equal metric values, the earlier
    one stays so credit goes to whoever found it first.
    """
    candidates = [
        r for r in rows if r.get(metric) is not None and math.isfinite(r[metric])
    ]
    if not candidates:
        return 0
    key_cols = list(key)
    with locked(path):
        old = read(path)
        new = pl.DataFrame(candidates, infer_schema_length=None)
        df = new if old is None else pl.concat([old, new], how='diagonal_relaxed')
        df = (
            df.with_row_index('order')
            .sort(metric, 'order')
            .unique(key_cols, keep='first', maintain_order=True)
            .drop('order')
            .sort(key_cols)
        )
        if old is None:
            improved = len(df)
        else:
            before = old.select(*key_cols, pl.col(metric).alias('before'))
            improved = (
                df.join(before, on=key_cols, how='left')
                .filter(
                    pl.col('before').is_null() | (pl.col(metric) < pl.col('before'))
                )
                .height
            )
        if improved:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            tmp = f'{path}.tmp'
            df.write_parquet(
                tmp, compression='zstd', compression_level=19, statistics=False
            )
            os.replace(tmp, path)
    return improved


def from_runs(
    solutions: Sequence[tuple[dict[str, Any], dict[str, Any]]],
    results_file: str,
    *,
    key: Sequence[str],
    metric: str,
) -> list[dict[str, Any]]:
    """Build best-known candidate rows from ``(row, solution)`` pairs."""
    found = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    return [
        {
            **{k: row[k] for k in key},
            metric: row[metric],
            'source': 'benchmark',
            **solution,
            **{k: row.get(k) for k in PROVENANCE},
            'found': found,
            'results_file': results_file,
        }
        for row, solution in solutions
        if solution
    ]
