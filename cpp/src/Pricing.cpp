// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#include "Pricing.h"

#include <algorithm>

Pricing::Pricing(const ProblemData & data)
	: data(data), stride(data.nTerminals + 1), nRoots(data.nRoots),
	  isRinged(data.topology == Topology::Ringed), hasRootBounds(data.hasRootBounds) {}

void Pricing::select(const Penalties & penalties)
{
	weights = penalties;
	nSelections++;
	// An index, as the iterators of std::array are pointers in some standard libraries and classes in others (MSVC)
	const auto found = size_t(std::ranges::find(tables, penalties.link, &Tables::linkPenalty) - tables.begin());
	const bool isCached = found < tables.size();
	Tables & selected = isCached ? tables[found] : *std::ranges::min_element(tables, {}, &Tables::lastUse);
	if (!isCached)
	{
		const auto N = size_t(stride), R = size_t(data.nRoots);
		selected.link.resize(N * N);
		selected.feeder.resize(N * R);
		selected.bestFeeder.resize(N);
		for (size_t k = 0; k < N * N; k++) selected.link[k] = data.pairLength[k] + (data.pairLink[k] == -1 ? penalties.link : 0.);
		for (size_t k = 0; k < N * R; k++) selected.feeder[k] = data.feederLength[k] + (data.isFeederAvailable[k] ? 0. : penalties.link);
		for (size_t i = 0; i < N; i++) selected.bestFeeder[i] = data.bestFeederLength[i] + (data.hasAvailableFeeder[i] ? 0. : penalties.link);
		selected.linkPenalty = penalties.link;
	}
	selected.lastUse = nSelections;
	linkCosts = selected.link.data();
	feederCosts = selected.feeder.data();
	bestFeederCosts = selected.bestFeeder.data();
}
