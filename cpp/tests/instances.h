// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#pragma once

// OptiWindNet sites as problems for the tests, generated at build time from tests/instances by
// instances_to_cpp.py (see tests/instances/__init__.py). A problem holds a site's coordinates, feeder and
// inter-terminal link lengths, crossings, optional blockage target overrides and, if its turbine power is unequal, its inflow and the capacity
// that the inflow is quantized for; the other bounds of the search are left to the tests.

#include "Params.h"

#include <string>
#include <vector>

std::vector<std::string> testInstanceNames();
Problem testInstance(const std::string & name);
