# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

"""Sphinx configuration of the documentation published at hgszerox.readthedocs.io."""

from importlib.metadata import version as _version

project = 'HGSzeroX'
author = 'Technical University of Denmark'
copyright = '2026, Technical University of Denmark'
release = _version('hgszerox')
version = release

extensions = [
    'myst_parser',
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.intersphinx',
]

# The pages include sections of README.md, whose headings keep their levels there
suppress_warnings = ['myst.header']
myst_heading_anchors = 3

# The docstrings follow the Google style
napoleon_google_docstring = True
napoleon_numpy_docstring = False
autodoc_member_order = 'bysource'
# The Attributes sections of the classes become fields, not entries that would clash
# with their properties
napoleon_use_ivar = True
autodoc_typehints = 'description'

intersphinx_mapping = {
    'python': ('https://docs.python.org/3', None),
    'numpy': ('https://numpy.org/doc/stable', None),
}

html_theme = 'furo'
html_title = f'HGSzeroX {release}'
exclude_patterns = ['_build']
