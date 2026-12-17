# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Suite specification and registry (see benchmarks/README.md)."""

import argparse
import importlib
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import polars as pl

BENCH_DIR = Path(__file__).resolve().parent
REPO = BENCH_DIR.parent
DATA = BENCH_DIR / 'data'
DEFAULT_SUITE = 'detoured'
SUITE_NAMES = ('detoured', 'sites')


@dataclass(frozen=True)
class Suite:
    """Definition of a benchmark suite."""

    name: str
    key: tuple[str, ...]
    metric: str
    metric_label: str
    kinds: tuple[str, ...]
    default_seeds: int
    default_limits: str
    best_known: Path
    add_run_args: Callable[[argparse.ArgumentParser], None]
    load_instances: Callable[[argparse.Namespace], list[dict[str, Any]]]
    worker_init: Callable[..., None]
    worker_initargs: Callable[
        [str, dict[str, str], argparse.Namespace], tuple[Any, ...]
    ]
    solve_one: Callable[[dict[str, Any]], dict[str, Any]]
    prepare_task: Callable[[dict[str, Any], dict[str, Any]], dict[str, Any]] | None = (
        None
    )
    extra_summary: (
        Callable[[pl.DataFrame], tuple[pl.DataFrame, list[pl.Expr], str]] | None
    ) = None
    legacy_metric: str | None = None


def get_suite(name: str) -> Suite:
    """Return a suite by name, importing its module on demand."""
    if name not in SUITE_NAMES:
        raise ValueError(
            f'Unknown suite {name!r}; choose from {", ".join(SUITE_NAMES)}'
        )
    return importlib.import_module(f'.{name}', __package__).SUITE
