# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""OptiWindNet sites as HGSzeroX problems (see ``export.py``).

``load(name)`` gives the problem arguments of :func:`hgszerox.solve` for a
site, apart from the bounds of the search, which the tests choose; the
``capacity`` of a site with ``inflow`` is the one its inflow is quantized for.
"""

import json
from functools import cache
from pathlib import Path

import numpy as np

DIR = Path(__file__).parent
MANIFEST = json.loads((DIR / 'manifest.json').read_text())
NAMES = tuple(MANIFEST)


@cache
def _arrays(name):
    with np.load(DIR / f'{name}.npz') as npz:
        arrays = {key: npz[key] for key in npz.files}
    for array in arrays.values():
        array.flags.writeable = False
    return arrays


def load(name):
    """Return the site's problem arguments of ``solve`` (read-only arrays)."""
    kwargs = dict(_arrays(name))
    if 'inflow' in kwargs:
        kwargs['capacity'] = MANIFEST[name]['capacity']
    return kwargs
