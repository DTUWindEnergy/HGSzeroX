# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Comparing builds against best-known solutions, paired by instance."""

from dataclasses import dataclass

import polars as pl

from .suite import DEFAULT_SUITE, Suite, get_suite


@dataclass(frozen=True)
class Comparison:
    """Tables produced by comparing the builds of a results DataFrame."""

    summary: pl.DataFrame
    footnote: str
    paired_overall: pl.DataFrame | None = None
    paired_by_kind: pl.DataFrame | None = None


def detect_suite(df: pl.DataFrame, requested: str | None = None) -> Suite:
    """Resolve the suite from --suite or the results file's ``suite`` column."""
    if requested:
        return get_suite(requested)
    if 'suite' in df.columns and df.height > 0:
        name = df['suite'][0]
        if isinstance(name, str) and name:
            return get_suite(name)
    return get_suite(DEFAULT_SUITE)


def _metric_column(df: pl.DataFrame, suite: Suite) -> str:
    if suite.metric in df.columns:
        return suite.metric
    if suite.legacy_metric and suite.legacy_metric in df.columns:
        return suite.legacy_metric
    raise KeyError(
        f'Results lack metric column {suite.metric!r} for suite {suite.name!r}'
    )


def summarize(
    df: pl.DataFrame,
    known: pl.DataFrame | None,
    suite: Suite,
    *,
    baseline: str | None = None,
) -> Comparison:
    """Compute per-run summary and instance-paired baseline differences."""
    metric = _metric_column(df, suite)
    if metric != suite.metric:
        df = df.with_columns(pl.col(metric).alias(suite.metric))
    key = list(suite.key)
    if known is not None:
        known_metric = _metric_column(known, suite)
        ref = known.select(*key, pl.col(known_metric).alias('best_known'))
    else:
        ref = (
            df.filter(pl.col('feasible'))
            .group_by(key)
            .agg(pl.col(suite.metric).min().alias('best_known'))
        )
    df = df.join(ref, on=key, how='left').with_columns(
        gap=pl.when(pl.col('feasible')).then(
            100 * (pl.col(suite.metric) / pl.col('best_known') - 1)
        )
    )
    extra_aggs: list[pl.Expr] = []
    footnote = ''
    if suite.extra_summary is not None:
        df, extra_aggs, footnote = suite.extra_summary(df)
    summary = (
        df.group_by('build', 'kind', 'limit')
        .agg(
            pl.len().alias('runs'),
            (~pl.col('feasible')).sum().alias('failed'),
            pl.col('gap').mean().round(4).alias('gap mean'),
            pl.col('gap').median().round(4).alias('gap median'),
            (pl.col('gap') < 1e-9).mean().round(3).alias('at best'),
            *extra_aggs,
            pl.col('iterations').mean().round(0),
        )
        .sort('kind', 'limit', 'build')
    )
    if not baseline:
        return Comparison(summary=summary, footnote=footnote)
    # Paired by instance: the seeds of an instance are averaged first, so that the
    # instance is the unit.
    per_instance = df.group_by('build', *key, 'limit').agg(pl.col('gap').mean())
    base = per_instance.filter(pl.col('build') == baseline).select(
        *key, 'limit', pl.col('gap').alias('base')
    )
    paired = (
        per_instance.filter(pl.col('build') != baseline)
        .join(base, on=[*key, 'limit'])
        .drop_nulls(['gap', 'base'])
        .with_columns(diff=pl.col('gap') - pl.col('base'))
    )

    def agg_paired(keys: list[str]) -> pl.DataFrame:
        return (
            paired.group_by(keys)
            .agg(
                pl.col('diff').mean().round(4).alias('mean diff'),
                (pl.col('diff').std() / pl.len().sqrt()).round(4).alias('stderr'),
                (pl.col('diff') < -1e-9).sum().alias('better'),
                (pl.col('diff') > 1e-9).sum().alias('worse'),
                pl.len().alias('instances'),
            )
            .sort(keys[1:] + ['build'])
        )

    return Comparison(
        summary=summary,
        footnote=footnote,
        paired_overall=agg_paired(['build', 'limit']),
        paired_by_kind=agg_paired(['build', 'kind', 'limit']),
    )


def compare(args) -> None:
    df = pl.read_parquet(args.results)
    suite = detect_suite(df, args.suite)
    bk_path = args.best_known or str(suite.best_known)
    known = pl.read_parquet(bk_path)
    result = summarize(df, known, suite, baseline=args.baseline)
    pl.Config.set_tbl_rows(200)
    pl.Config.set_tbl_cols(30)
    pl.Config.set_tbl_width_chars(250)
    pl.Config.set_tbl_hide_dataframe_shape(True)
    pl.Config.set_tbl_hide_column_data_types(True)
    print(f'Per run (gap: % of {suite.metric_label} above the best known)\n')
    print(result.summary)
    if result.footnote:
        print(f'\n{result.footnote}\n')
    else:
        print('\n  at best: share of runs that delivered the best known length\n')
    if not args.baseline:
        return
    print(
        f'Paired with {args.baseline} by instance '
        f'(mean over seeds; % of {suite.metric_label}; negative is better)\n'
    )
    print(result.paired_overall)
    print(result.paired_by_kind)
