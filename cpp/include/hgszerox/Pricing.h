// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#ifndef PRICING_H
#define PRICING_H

#include "Individual.h"

#include <array>
#include <concepts>

// Ends of a route: its first and last terminals (0 if empty) and its number of terminals
struct RouteEnds
{
	int first;
	int last;
	int count;
	bool operator==(const RouteEnds &) const = default;
};

// Penalized costs of the inter-terminal and feeder links and of the violations of the groups under a set of penalty weights:
// the prices that the local search, Split and the crossover of a thread share. The costs of the inter-terminal
// and feeder links are tabulated for the last few link penalties used, since the search alternates between the
// current penalties and those of the repairs.
class Pricing
{
public:
	explicit Pricing(const ProblemData & data);

	// Makes the prices those of the given penalty weights
	void select(const Penalties & penalties);

	// Length of the link between internal indices i and j, plus the link penalty if it is not available (zero
	// if either is the root), and the row of these costs from i
	double cost(int i, int j) const { return linkCosts[i * stride + j]; }
	const double * row(int i) const { return linkCosts + size_t(i) * size_t(stride); }

	// Feeder link cost of a group with these ends: for a ring, the feeder link of each end; for a radial subtree,
	// that of the end whose feeder link is available, or of the cheaper end if both or neither are (as isFedAtLast chooses).
	// The feeder links go to the given roots (the first's for a radial subtree) when the problem has root bounds,
	// otherwise to the best root of each end.
	double feederCost(const RouteEnds & ends, RootPair roots) const
	{
		if (ends.count == 0) return 0.;
		if (hasRootBounds) return feederCostForRoots(ends, roots);
		return bestFeederCost(ends);
	}
	// Feeder link cost of a group with these ends at the best roots of its ends, whatever the root bounds
	double bestFeederCost(const RouteEnds & ends) const
	{
		return chooseFeeder(ends.count, bestFeederCosts[ends.first], bestFeederCosts[ends.last],
			data.hasAvailableFeeder[ends.first], data.hasAvailableFeeder[ends.last]);
	}
	double feederCostForRoots(const RouteEnds & ends, RootPair roots) const
	{
		if (ends.count == 0) return 0.;
		const size_t kf = size_t(ends.first) * size_t(nRoots) + size_t(roots.first);
		const size_t kl = size_t(ends.last) * size_t(nRoots) + size_t(isRinged ? roots.last : roots.first);
		return chooseFeeder(ends.count, feederCosts[kf], feederCosts[kl], data.isFeederAvailable[kf], data.isFeederAvailable[kl]);
	}

	// Penalty of the load of a group, and of the excess load of the larger arm of a ring if any
	double loadPenalty(double load, double armExcess = 0.) const { return (armExcess + data.groupLoadViolation(load)) * weights.load; }
	double groupsPenalty(int nGroups) const { return std::max<int>(0, data.groupsMin - nGroups) * weights.groups; }
	double rootPenalty(const RootLoads & loads) const
	{
		return weights.groups * loads.feederViolation(data) + weights.load * loads.overflow(data);
	}
	// Change from before of the root penalty of loads if apply(1) changes them, apply(-1) undoing the change
	double rootPenaltyChange(RootLoads & loads, double before, std::invocable < int > auto && apply) const
	{
		apply(1);
		const double after = rootPenalty(loads);
		apply(-1);
		return after - before;
	}

private:
	struct Tables { double linkPenalty = -1.; int lastUse = -1; std::vector < double > link, feeder, bestFeeder; };

	const ProblemData & data;
	const int stride;							// T + 1
	const int nRoots;
	const bool isRinged, hasRootBounds;			// Copies of data's, read on every feeder link price
	Penalties weights;
	std::array < Tables, 3 > tables;
	int nSelections = 0;
	const double * linkCosts = nullptr;			// [i * (T + 1) + j] of the selected tables
	const double * feederCosts = nullptr;		// [i * R + r] Feeder link length of terminal i to root r, plus the link penalty if unavailable
	const double * bestFeederCosts = nullptr;	// [i] Cost of the best feeder link of terminal i, to any root

	// The feeder links of a ring's two ends, or the feeder link of one end of a radial subtree: the available one, or
	// the cheaper if both or neither are
	double chooseFeeder(int count, double costFirst, double costLast, char availFirst, char availLast) const
	{
		if (isRinged) return costFirst + costLast;
		if (count == 1) return costFirst;
		if (availFirst != availLast) return availFirst ? costFirst : costLast;
		return std::min<double>(costFirst, costLast);
	}
};

#endif
