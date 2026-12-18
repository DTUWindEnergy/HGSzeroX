// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#ifndef AUTOTUNE_H
#define AUTOTUNE_H

#include "Params.h"
#include <string>

/* AUTOTUNE (see AlgorithmParameters::autotune)
 * The fewer GA iterations a budget affords, the better a smaller population does: below about 1,000
 * iterations, halving the subpopulations and the grace period and starting from as many individuals as a
 * halved subpopulation holds gives shorter networks, and up to about 2,500, starting from subpopSize
 * individuals instead of 2 * subpopSize does (measurements of 2026-12-09 on OptiWindNet problems,
 * artifacts/search-experiments/short_time, made with HGS-CVRP's mu and lambda and initial populations of
 * 24, 2 * mu and 4 * mu individuals, within 10% of these). The levels, their thresholds and the estimate of
 * the iterations were calibrated with subpopulations of kSubpopSize and a grace period of kGracePeriod, which
 * autotune uses in place of the given ones (see Params). The decision is taken once per solve, after the
 * first probeSize() initial individuals, which every level builds, from their cost and the budget left; it
 * holds for the restarts. */

// The population a solve starts from: the level chosen by autotune and its sizes
struct Tuning
{
	std::string level = "off";		// "off", or the level chosen: "short", "medium" or "long"
	int subpopSize = 0;				// Members of each subpopulation
	int gracePeriod = 0;			// Insertions during which a new member is not removed
	int initialSize = 0;			// Individuals of an initial population
	double expectedIterations = 0.;	// GA iterations expected of the budget at this level: infinite without a limit, NaN when off
};

namespace Autotune
{
	// The subpopulation size and grace period the levels were calibrated with
	inline constexpr int kSubpopSize = 45;
	inline constexpr int kGracePeriod = 20;

	// Initial individuals built before autotune decides: those of the short level
	inline int probeSize(int subpopSize) { return subpopSize / 2 > 2 ? subpopSize / 2 : 2; }

	// The population for the given parameters: without autotune, their subpopulation size and grace period and
	// 2 * subpopSize initial individuals; with it, the level that suits the budget, chosen from the active solve
	// time of one initial individual (0 if unmeasured), the individuals of the population so far and the active
	// solve time left to the solve over all its workers (thread-seconds)
	Tuning decide(const Params & params, double perIndividual, int built, double remainingThreadSeconds);
}

#endif
