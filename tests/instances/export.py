# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Export OptiWindNet sites as HGSzeroX test instances.

Needs OptiWindNet, which the tests do not: run it from the repository root
with ``python -m tests.instances.export [name ...]`` to (re)write the instances
named, or all of them.

An instance holds the problem arguments that OptiWindNet's ``HGSzeroX`` passes
to :func:`hgszerox.solve` for a site (its ``hgszerox_problem``): coordinates,
feeder and inter-terminal link lengths, unavailable inter-terminal and feeder
links, crossings, optional blockage target overrides for obstructed feeder
links, plus the inflow of sites with unequal turbine power. The bounds of the
search (capacity, topology, feeder link and root bounds) are left to the tests,
except for the capacity that the inflow of unequal turbine power is quantized
for, which ``manifest.json`` records along with the origin of each instance.
"""

import json
import subprocess
import sys
from fractions import Fraction
from importlib.metadata import version
from pathlib import Path

import numpy as np
import optiwindnet
from optiwindnet.constraints import NetworkConstraints
from optiwindnet.importer import load_repository
from optiwindnet.mesh import make_planar_embedding
from optiwindnet.metaheuristics import HGSzeroX
from optiwindnet.synthetic import toyfarm

DIR = Path(__file__).parent
MANIFEST = DIR / 'manifest.json'

# OptiWindNet location handle, and the cable capacity in the unit of the
# turbine power for sites whose turbine power is unequal
SITES = {
    'toy': None,
    'cazzaro_2022': None,
    'neart': None,
    'triborkum': Fraction(30),
    'walneyext': Fraction(45),
    'morayeast': None,
    'london': None,
}

DTYPES = {
    'coords': np.float64,
    'd2root': np.float64,
    'links': np.int32,
    'link_length': np.float64,
    'unavailable': np.int32,
    'blockage_targets': np.int32,
    'crossing_pairs': np.int32,
    'crossing_triples': np.int32,
    'inflow': np.int32,
}


def _origin():
    """Git commit of the OptiWindNet sources imported, or its version outside Git."""
    source = Path(optiwindnet.__file__).parent
    try:
        return subprocess.run(
            [
                'git',
                '-C',
                str(source),
                'describe',
                '--always',
                '--dirty',
                '--abbrev=10',
            ],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return version('optiwindnet')


def _location(handle):
    if handle == 'toy':
        return toyfarm()
    return getattr(load_repository(), handle)


def capture(handle, capacity_nominal):
    """Return the problem arrays and the resolved capacity of a site's search."""
    L = _location(handle)
    P, A = make_planar_embedding(L)
    constraints = (
        NetworkConstraints(capacity=8)
        if capacity_nominal is None
        else NetworkConstraints(capacity_nominal=capacity_nominal)
    )
    problem = HGSzeroX(P, A, constraints).hgszerox_problem
    arrays = {
        key: np.ascontiguousarray(problem[key], dtype=dtype)
        for key, dtype in DTYPES.items()
        if problem.get(key) is not None
    }
    return L, arrays, problem['capacity']


def main(names):
    manifest = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}
    for name in names or SITES:
        capacity_nominal = SITES[name]
        L, arrays, capacity = capture(name, capacity_nominal)
        np.savez_compressed(DIR / f'{name}.npz', **arrays)
        T, R = L.graph['T'], L.graph['R']
        entry = {
            'site': L.name,
            'T': T,
            'R': R,
            'links': len(arrays['links']),
            'crossing_pairs': len(arrays['crossing_pairs']),
            'crossing_triples': len(arrays['crossing_triples']),
            'optiwindnet': _origin(),
        }
        if 'inflow' in arrays:
            entry['capacity_nominal'] = str(capacity_nominal)
            entry['capacity'] = capacity
        manifest[name] = entry
        print(name, entry)
    MANIFEST.write_text(json.dumps(dict(sorted(manifest.items())), indent=2) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])
