# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Sampling the detoured benchmark instances from graphdb and OptiWindNet's repository.

See benchmarks/README.md.
"""

import json
import random
import sqlite3
import sys
import time

import polars as pl

from . import best_known
from .detoured import KEY, site_of, use_optiwindnet


def graphdb_rows(path: str) -> pl.DataFrame:
    con = sqlite3.connect(f'file:{path}?mode=ro', uri=True)
    rows = con.execute(
        """select r.id, hex(r.nodes_id), n.name, r.T, r.R, r.capacity, r.length,
                  r.detextra, r.D, r.runtime, r.tentative, r.feeders_per_root,
                  m.solver_name, m.options
           from routeset r join method m on r.method_id = m.digest
                join nodeset n on n.digest = r.nodes_id"""
    ).fetchall()
    con.close()
    out = []
    for (
        id_,
        digest,
        name,
        T,
        R,
        cap,
        length,
        detextra,
        D,
        runtime,
        tentative,
        feeders,
        solver,
        options,
    ) in rows:
        options = json.loads(options)
        cvrp = solver in (
            'HGS-CVRP',
            'LKH-3',
        )  # they solve the CVRP: paths, any number of feeder links
        out.append(
            {
                'routeset': id_,
                'digest': digest.lower(),
                'name': name,
                'site': site_of(name),
                'T': T,
                'R': R,
                'capacity': cap,
                'length': length,
                'detextra': detextra or 0.0,
                'D': D or 0,
                'runtime': runtime or 0.0,
                'valid': tentative in (None, 'null', '[]'),
                'feeders': sum(json.loads(feeders)),
                'topology': options.get('topology') or ('radial' if cvrp else None),
                'feeder_limit': options.get('feeder_limit')
                or ('unlimited' if cvrp else None),
                'milp': solver.startswith('pyomo'),
                'solver': solver,
            }
        )
    return pl.DataFrame(out)


def detour_heavy(milp: pl.DataFrame, args) -> tuple[pl.DataFrame, int]:
    """Instances whose shortest qualifying MILP routeset has upper-half detextra."""
    passing = (
        milp.filter(
            pl.col('valid')
            & (pl.col('capacity') >= args.min_capacity)
            & (pl.col('D') > 0)
            & (pl.col('detextra') > 0)
            & (pl.col('runtime') > args.min_runtime)
            & (pl.col('T') >= args.min_terminals)
        )
        .sort('length')
        .group_by('digest', 'capacity')
        .agg(
            pl.col('name', 'site', 'T', 'R').first(),
            pl.col('detextra').first().alias('milp_detextra'),
            pl.col('runtime').first().alias('milp_runtime'),
        )
        .sort('digest', 'capacity')
    )
    return passing.filter(
        pl.col('milp_detextra') >= pl.col('milp_detextra').median()
    ), len(passing)


def stratified(df: pl.DataFrame, n: int, bands: list[int], per_site: int, rng) -> list:
    """Up to n rows in equal shares of the T bands, capped per site."""
    by_band: dict[int, list] = {}
    for row in df.iter_rows(named=True):
        by_band.setdefault(sum(row['T'] >= lower for lower in bands), []).append(row)
    for rows in by_band.values():
        rng.shuffle(rows)
    chosen = []
    per: dict[str, int] = {}
    while len(chosen) < n and any(by_band.values()):  # round robin over the bands
        for b in sorted(by_band):
            rows = by_band[b]
            while rows and per_site and per.get(rows[-1]['site'], 0) >= per_site:
                rows.pop()
            if rows and len(chosen) < n:
                row = rows.pop()
                per[row['site']] = per.get(row['site'], 0) + 1
                chosen.append(row)
    return chosen


def multiroot_locations(db: pl.DataFrame, args) -> pl.DataFrame:
    """Every multi-root location of OptiWindNet's repository at every capacity."""
    from optiwindnet.db.storage import packnodes
    from optiwindnet.importer import load_repository

    figures = {
        (r['digest'], r['capacity']): r
        for r in db.filter(pl.col('milp') & pl.col('valid'))
        .sort('length')
        .unique(['digest', 'capacity'], keep='first', maintain_order=True)
        .iter_rows(named=True)
    }
    low, _, high = args.multiroot_capacities.partition('-')
    excluded = (
        set(args.multiroot_exclude.split(',')) if args.multiroot_exclude else set()
    )
    repository = load_repository(read_powers=False)
    rows = []
    for handle in sorted(repository._fields):
        L = getattr(repository, handle)
        if L.graph['R'] < 2 or L.graph['T'] < args.min_terminals or handle in excluded:
            continue
        digest = packnodes(L)['digest'].hex()
        for capacity in range(int(low), int(high or low) + 1):
            milp = figures.get((digest, capacity), {})
            rows.append(
                {
                    'digest': digest,
                    'handle': handle,
                    'name': L.name,
                    'site': L.graph.get('name', L.name),
                    'T': L.graph['T'],
                    'R': L.graph['R'],
                    'capacity': capacity,
                    'milp_detextra': milp.get('detextra'),
                    'milp_runtime': milp.get('runtime'),
                }
            )
    return pl.DataFrame(rows)


def graphdb_references(
    path: str, db: pl.DataFrame, instances: pl.DataFrame
) -> list[dict]:
    """Best-known rows of the shortest valid graphdb routesets of radial instances."""
    radial = instances.filter(pl.col('kind') == 'radial').select('digest', 'capacity')
    best = (
        db.filter(
            pl.col('valid')
            & (pl.col('R') == 1)
            & (pl.col('topology') == 'radial')
            & (pl.col('feeders') <= (pl.col('T') / pl.col('capacity')).ceil() + 1)
        )
        .sort('length')
        .unique(['digest', 'capacity'], keep='first', maintain_order=True)
        .select('digest', 'capacity', 'routeset', 'length', 'solver')
        .join(radial, on=['digest', 'capacity'])
    )
    con = sqlite3.connect(f'file:{path}?mode=ro', uri=True)
    detours = dict(
        con.execute(
            f'select id, D from routeset where id in ({",".join("?" * len(best))})',
            best['routeset'].to_list(),
        )
    )
    con.close()
    found = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    return [
        {
            'digest': r['digest'],
            'kind': 'radial',
            'capacity': r['capacity'],
            'detoured_length': r['length'],
            'source': 'graphdb',
            'graphdb_routeset': r['routeset'],
            'graphdb_solver': r['solver'],
            'D': detours[r['routeset']],
            'found': found,
        }
        for r in best.iter_rows(named=True)
    ]


def sample(args) -> None:
    use_optiwindnet(args.optiwindnet)
    rng = random.Random(args.seed)
    bands = [int(x) for x in args.t_bands.split(',')]
    db = graphdb_rows(args.graphdb)

    heavy, n_passing = detour_heavy(
        db.filter(
            (pl.col('R') == 1)
            & (pl.col('topology') == 'radial')
            & pl.col('milp')
            & (pl.col('feeder_limit') == 'min_plus1')
        ),
        args,
    )
    print(
        f'radial: {n_passing} instances pass the filter, '
        f'{len(heavy)} in the upper half of detextra '
        f'(at least {heavy["milp_detextra"].min():.4%})',
        file=sys.stderr,
    )
    chosen = stratified(heavy, args.radial, bands, args.per_site, rng)
    instances: list[dict] = [
        dict(r, kind='radial', max_feeders='min+1') for r in chosen
    ]

    taken = {r['digest'] for r in chosen}
    for r in stratified(
        heavy.filter(~pl.col('digest').is_in(taken)),
        args.ringed,
        bands,
        args.per_site,
        rng,
    ):
        instances.append(dict(r, kind='ringed', max_feeders=None))

    multi = multiroot_locations(db, args)
    print(
        f'multiroot: {multi["digest"].n_unique()} repository locations, '
        f'{len(multi)} instances',
        file=sys.stderr,
    )
    for r in stratified(multi, args.multiroot, bands, 0, rng):
        for kind in ('multiroot', 'multiroot_ringed'):
            instances.append(dict(r, kind=kind, source='repository', max_feeders=None))

    for inst in instances:
        inst.setdefault('source', 'graphdb')
        inst.setdefault('handle', None)
    df = pl.DataFrame(instances, infer_schema_length=None).select(
        'digest',
        'kind',
        'capacity',
        'source',
        'handle',
        'name',
        'site',
        'T',
        'R',
        'max_feeders',
        'milp_detextra',
        'milp_runtime',
    )
    df.write_parquet(args.out)

    improved = best_known.merge(
        args.best_known,
        graphdb_references(args.graphdb, db, df),
        key=KEY,
        metric='detoured_length',
    )
    labels = [f'T{lo}+' for lo in bands]
    print(
        df.with_columns(
            band=pl.col('T').map_elements(
                lambda t: labels[sum(t >= lo for lo in bands) - 1], pl.String
            )
        )
        .group_by('kind', 'band')
        .agg(
            pl.len().alias('instances'),
            pl.col('site').n_unique().alias('sites'),
            pl.col('capacity').min().alias('cap min'),
            pl.col('capacity').max().alias('cap max'),
            (100 * pl.col('milp_detextra')).median().round(3).alias('detextra med %'),
        )
        .sort('kind', 'band'),
        file=sys.stderr,
    )
    print(
        f'Wrote {args.out}; graphdb routesets improved {improved} best known '
        f'solutions in {args.best_known}',
        file=sys.stderr,
    )
