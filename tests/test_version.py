# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

from importlib.metadata import version

import hgszerox


def test_version_matches_metadata():
    # The version file is generated at build time; a wheel without it would fail to
    # import.
    assert hgszerox.__version__ == version('hgszerox')
