// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

#pragma once

#include <stdexcept>

#include "Individual.h"
#include "Params.h"

struct DecodedSolution
{
	std::vector<std::vector<int>> groups;
	std::vector<RootPair> groupRoots;
	std::vector<int> ringSplits;
};

struct SolutionEntry
{
	std::vector<uint8_t> linkBits;        // Packed big-endian (E inter-terminal link bits + T * R feeder link bits); empty if !isSearchFeasible
	int nLinkBits = 0;                   // Number of valid bits in linkBits (0 when linkBits is empty)
	double length = 0.;
	std::vector<int> blockage;

	// Reconstruct groups, groupRoots, and ringSplits together in a single unpack of linkBits.
	DecodedSolution decode() const;

	// Reconstruct canonical 0-based groups (fed end first; rings oriented with front < back) on demand from linkBits,
	// or return the directly stored groups when linkBits is empty.
	std::vector<std::vector<int>> groups() const;

	// Roots of each group in groups(): those of the feeder links of its first and of its last terminal.
	std::vector<RootPair> groupRoots() const;

	// Prefix sizes for rings with a specified arm capacity, matching the orientation of groups().
	std::vector<int> ringSplits() const;

	std::shared_ptr<const ProblemData> problemData;
	std::vector<std::vector<int>> directGroups;
	std::vector<RootPair> directGroupRoots;
};

struct SolveResult
{
	SolutionEntry best;
	std::vector<SolutionEntry> pool;
	bool feasible = false;
	double loadViolation = 0.;
	int feedersShortfall = 0;                // Feeder links missing below feedersMin
	int unavailable = 0, crossings = 0;
	int rootFeedersViolation = 0;
	double rootLoadViolation = 0.;
	double discoveryTime = 0.;               // Active solve time when the best candidate was recorded
	double activeTime = 0.;                  // Active solve time, which timeLimit bounds (see Params::activeSeconds)
	std::string tuning;                      // Autotune level: "off", "short", "medium" or "long" (see Autotune)
	double tuningIterations = 0.;            // GA iterations autotune expected of the budget when it chose the level (infinite without a limit, NaN when off)
	// Search position when the best candidate was recorded: restarts performed, and iterations of that restart counting
	// the one in progress (0: while building its population, or from the initial solutions)
	int discoveryRestart = 0, discoveryIter = 0;
	int nRestarts = 0, nIterations = 0;     // Population restarts performed, and iterations across all restarts
	// Stopping reason: "singleton" (single terminal), "time_limit" (activeTime >= timeLimit),
	// "iteration_limit" (iterations >= maxIter), or "no_improvement" (stagnated after maxRestarts restarts).
	std::string termination;
};

// An initial solution given to solveProblem() is malformed or infeasible. Its message names the rejected initial
// solution, so that callers can tell it apart from invalid options or an invalid problem.
struct InitialSolutionError : std::invalid_argument
{
	using std::invalid_argument::invalid_argument;
};

// Run an independent search over an immutable, prepared problem, starting from the initial solutions given as packed
// big-endian linkbits. Throws InitialSolutionError if one of them is malformed or infeasible.
SolveResult solveProblem(std::shared_ptr<const ProblemData> problem, const AlgorithmParameters & options,
	const std::vector<std::vector<uint8_t>> & initialLinkBits = {},
	bool verbose = false, std::ostream & log = std::cout);
