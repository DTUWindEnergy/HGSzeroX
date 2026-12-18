// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#include "Autotune.h"

#include <algorithm>
#include <cmath>
#include <limits>

Tuning Autotune::decide(const Params & params, double perIndividual, int built, double remainingThreadSeconds)
{
	const AlgorithmParameters & ap = params.ap;
	Tuning tuning;
	if (!ap.autotune)
	{
		tuning.subpopSize = ap.subpopSize;
		tuning.gracePeriod = ap.gracePeriod;
		tuning.initialSize = 2 * ap.subpopSize;
		tuning.expectedIterations = std::numeric_limits<double>::quiet_NaN();
		return tuning;
	}

	constexpr double kShortIterations = 1000.;
	constexpr double kLongIterations = 2500.;

	// GA iterations of the budget left once a level's initial individuals are built, -1 without a limit. The
	// active solve time of an iteration relative to an initial individual, whose local search starts from a
	// random solution, rises with the GA's budget B in initial individuals, as the penalties settle and more
	// offspring need repairing: k B^0.234, so that B^0.766 / k iterations fit. Fitted to the solves of the
	// detoured benchmark (2026-12-18, 416 instances, 0.2 to 2 s on one thread), with k growing slowly with the
	// terminals, a fifth higher for rings and a sixth lower for several roots, it puts the iterations of 8 in
	// 10 solves within a quarter. The subpopulations of the short and medium levels speed iterations up by 8%
	// and 3%
	const double k = std::exp(-2.278) * std::pow(std::clamp(params.nTerminals, 50, 200), -0.089)
		* (params.topology == Topology::Ringed ? 1.2 : 1.) * (params.d().nRoots > 1 ? 0.836 : 1.);
	auto expectedIterations = [&](int initial, double speedUp) {
		double expected = -1.;
		if (ap.timeLimit > 0. && perIndividual > 0.)
		{
			const double budget = std::max(0., remainingThreadSeconds - std::max(0, initial - built) * perIndividual) / perIndividual;
			expected = speedUp * std::pow(budget, 0.766) / k;
		}
		else if (ap.timeLimit > 0. && built == 0)
			expected = 0.;
		if (ap.maxIter > 0) expected = (expected < 0.) ? ap.maxIter : std::min<double>(expected, ap.maxIter);
		return expected;
	};

	// The level follows from the iterations the long level would have
	const int subpopSize = ap.subpopSize;
	const double iterations = expectedIterations(2 * subpopSize, 1.);
	double expected = iterations;
	tuning.subpopSize = subpopSize;
	tuning.gracePeriod = ap.gracePeriod;
	if (iterations < 0. || iterations >= kLongIterations)
	{
		tuning.level = "long";
		tuning.initialSize = 2 * subpopSize;
	}
	else if (iterations >= kShortIterations)
	{
		tuning.level = "medium";
		tuning.initialSize = subpopSize;
		expected = expectedIterations(tuning.initialSize, 1.03);
	}
	else
	{
		tuning.level = "short";
		tuning.subpopSize = std::max(2, subpopSize / 2);
		tuning.gracePeriod = std::min(ap.gracePeriod / 2, tuning.subpopSize - 1);
		tuning.initialSize = tuning.subpopSize;
		expected = expectedIterations(tuning.initialSize, 1.08);
	}
	tuning.expectedIterations = (expected < 0.) ? std::numeric_limits<double>::infinity() : expected;
	return tuning;
}
