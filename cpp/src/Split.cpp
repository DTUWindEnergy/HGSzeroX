// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#include "Split.h"
#include <stdexcept>

template < std::invocable < int, double > Visitor >
void Split::forEachGroup(int i, bool isLoadBounded, Visitor visit) const
{
	const ProblemData & data = params.d();
	const int T = params.nTerminals;
	const double loadAllowance = 1.5 * data.groupLoadMax;
	const double baseLinkCost = prefixLinkCost[i + 1];
	const double baseLoad = prefixLoad[i];
	const int armCap = data.armCapacity;
	int split = i;
	for (int j = i + 1; j <= T; j++)
	{
		const double load = prefixLoad[j] - baseLoad;
		if (isLoadBounded && j > i + 1 && load > loadAllowance) break;
		const double linkCost = prefixLinkCost[j] - baseLinkCost;
		const double feederCost = pricing.bestFeederCost({.first = tour[i + 1], .last = tour[j], .count = j - i});
		double armExcess = 0.;
		if (armCap)
		{
			double leftLoad = prefixLoad[split] - baseLoad;
			while (split < j)
			{
				const double nextLeft = prefixLoad[split + 1] - baseLoad;
				if (std::abs(2. * nextLeft - load) > std::abs(2. * leftLoad - load)) break;
				leftLoad = nextLeft;
				++split;
			}
			armExcess = std::max(0., std::max(leftLoad, load - leftLoad) - armCap);
		}
		visit(j, linkCost + feederCost + pricing.loadPenalty(load, armExcess));
	}
}

int Split::splitUnlimited()
{
	const int T = params.nTerminals;
	nGroups[0] = 0;
	potential[0] = 0.;
	std::fill(potential.begin() + 1, potential.begin() + T + 1, std::numeric_limits<double>::infinity());
	for (int i = 0; i < T; i++)
	{
		if (!std::isfinite(potential[i])) continue;
		forEachGroup(i, true, [&](int j, double cost) {
			if (potential[i] + cost < potential[j])
			{
				potential[j] = potential[i] + cost;
				pred[j] = i;
				nGroups[j] = nGroups[i] + 1;
			}
		});
	}
	return !std::isfinite(potential[T]) ? -1 : nGroups[T];
}

bool Split::splitLimited(int maxK, bool isLoadBounded)
{
	const int T = params.nTerminals;
	const int N = T + 1;
	potential.resize(size_t(maxK + 1) * N);
	pred.resize(potential.size());
	std::fill(potential.begin(), potential.end(), std::numeric_limits<double>::infinity());
	potential[0] = 0.;
	for (int k = 0; k < maxK; k++)
		for (int i = k; i < T; i++)
		{
			const double base = potential[k * N + i];
			if (!std::isfinite(base)) continue;
			forEachGroup(i, isLoadBounded, [&](int j, double cost) {
				double & target = potential[(k + 1) * N + j];
				if (base + cost < target)
				{
					target = base + cost;
					pred[(k + 1) * N + j] = i;
				}
			});
		}
	bool isReached = false;
	for (int k = 1; k <= maxK; k++)
		if (std::isfinite(potential[k * N + T]))
		{
			isReached = true;
			potential[k * N + T] += pricing.groupsPenalty(k);
		}
	return isReached;
}

void Split::generalSplit(Individual & indiv, int nMaxGroups, std::minstd_rand & rng, bool evaluate)
{
	const ProblemData & data = params.d();
	const int T = params.nTerminals;
	const int N = T + 1;
	pricing.select(params.penalties);
	for (int p = 1; p <= T; p++) tour[p] = p;
	std::shuffle(tour.begin() + 1, tour.end(), rng);
	prefixLinkCost[0] = 0.;
	prefixLoad[0] = 0.;
	for (int p = 1; p <= T; p++)
	{
		const int u = tour[p];
		prefixLoad[p] = prefixLoad[p - 1] + data.inflow[u];
		prefixLinkCost[p] = (p > 1) ? (prefixLinkCost[p - 1] + pricing.cost(tour[p - 1], u)) : 0.;
	}
	if ((int)indiv.chromR.size() != params.maxGroups) indiv.chromR.resize(size_t(params.maxGroups));
	for (auto & group : indiv.chromR) group.clear();
	if (data.hasRootBounds && (int)indiv.chromRoot.size() != params.maxGroups) indiv.chromRoot.resize(size_t(params.maxGroups));

	auto fill = [&](int k, int end, auto predecessor) {
		for (int r = k - 1; r >= 0; r--)
		{
			const int begin = predecessor(r + 1, end);
			for (int p = begin + 1; p <= end; p++) indiv.chromR[r].push_back(tour[p]);
			if (data.hasRootBounds && !indiv.chromR[r].empty())
				indiv.chromRoot[r] = defaultRoots(data, indiv.chromR[r].front(), indiv.chromR[r].back());
			end = begin;
		}
		if (end != 0) throw std::logic_error("Split did not reach the start of the tour: this should not occur in HGS");
	};

	// First without bounding the number of groups, which is cheap and usually within the bounds
	int nGroups = splitUnlimited();
	if (nGroups > 0 && nGroups <= params.maxGroups && nGroups >= data.groupsMin)
	{
		fill(nGroups, T, [&](int, int end) { return pred[end]; });
		if (evaluate || data.armCapacity) indiv.evaluateCompleteCost(params);
		return;
	}

	// Otherwise with each number of groups up to the limit, choosing the cheapest with its penalty
	const int lowerBound = (int)std::ceil(data.totalInflow / data.groupLoadMax);
	const int maxK = std::min<int>(params.maxGroups, std::max<int>(std::max<int>(nMaxGroups, lowerBound), data.groupsMin));
	if (!splitLimited(maxK, true) && !splitLimited(maxK, false))
		throw std::runtime_error("Split found no way of cutting the giant tour into groups: this should not occur in HGS");
	int bestK = -1;
	for (int k = 1; k <= maxK; k++)
		if (std::isfinite(potential[k * N + T]) && (bestK < 0 || potential[k * N + T] < potential[bestK * N + T]))
			bestK = k;
	fill(bestK, T, [&](int k, int end) { return pred[k * N + end]; });
	if (evaluate || data.armCapacity) indiv.evaluateCompleteCost(params);
}

Split::Split(const Params & params, Pricing & pricing)
	: params(params),
	  pricing(pricing),
	  potential(size_t(params.nTerminals + 1), std::numeric_limits<double>::infinity()),
	  pred(size_t(params.nTerminals + 1), 0),
	  tour(size_t(params.nTerminals + 1), 0),
	  prefixLinkCost(size_t(params.nTerminals + 1), 0.),
	  prefixLoad(size_t(params.nTerminals + 1), 0.),
	  nGroups(size_t(params.nTerminals + 1), 0)
{}
