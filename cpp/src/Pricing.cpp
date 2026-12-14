#include "Pricing.h"

#include <algorithm>

Pricing::Pricing(const ProblemData & data)
	: data(data), stride(data.nbTerminals + 1), nbRoots(data.nbRoots),
	  isRinged(data.topology == Topology::Ringed), hasRootBounds(data.hasRootBounds) {}

void Pricing::select(const Penalties & penalties)
{
	weights = penalties;
	nbSelections++;
	auto found = std::ranges::find(tables, penalties.link, &Tables::linkPenalty);
	Tables & selected = (found != tables.end()) ? *found : *std::ranges::min_element(tables, {}, &Tables::lastUse);
	if (found == tables.end())
	{
		const size_t N = size_t(stride), R = size_t(data.nbRoots);
		selected.link.resize(N * N);
		selected.feeder.resize(N * R);
		selected.bestFeeder.resize(N);
		for (size_t k = 0; k < N * N; k++) selected.link[k] = data.pairLength[k] + (data.pairLink[k] == -1 ? penalties.link : 0.);
		for (size_t k = 0; k < N * R; k++) selected.feeder[k] = data.feederLength[k] + (data.isFeederAvailable[k] ? 0. : penalties.link);
		for (size_t i = 0; i < N; i++) selected.bestFeeder[i] = data.bestFeederLength[i] + (data.hasAvailableFeeder[i] ? 0. : penalties.link);
		selected.linkPenalty = penalties.link;
	}
	selected.lastUse = nbSelections;
	linkCosts = selected.link.data();
	feederCosts = selected.feeder.data();
	bestFeederCosts = selected.bestFeeder.data();
}
