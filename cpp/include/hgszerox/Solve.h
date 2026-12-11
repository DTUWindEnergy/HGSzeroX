#pragma once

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
	std::vector<uint8_t> linkBits;        // Packed big-endian (E terminal-link bits + T * R feeder bits); empty if !isSearchFeasible
	int nbLinkBits = 0;                   // Number of valid bits in linkBits (0 when linkBits is empty)
	double length = 0.;
	std::vector<int> blockage;

	// Reconstruct groups, groupRoots, and ringSplits together in a single unpack of linkBits.
	DecodedSolution decode() const;

	// Reconstruct canonical 0-based groups (fed end first; rings oriented with front < back) on demand from linkBits,
	// or return the directly stored groups when linkBits is empty.
	std::vector<std::vector<int>> groups() const;

	// Roots of each group in groups(): those of the feeders of its first and of its last terminal.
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
	int feedersShortfall = 0, unavailable = 0, crossings = 0;
	int rootFeedersViolation = 0;
	double rootLoadViolation = 0.;
	double activeTime = 0., discoveryTime = 0.; // Active solve time at completion and at discovery (see Params::activeSeconds)
	// Search position when the best candidate was recorded: restarts performed, and iterations of that restart counting
	// the one in progress (0: while building its population, or from the initial solutions)
	int discoveryRestart = 0, discoveryIter = 0;
	int nbRestarts = 0, nbIterations = 0;     // Population restarts performed, and iterations across all restarts
	std::string tuning;                       // Autotune level chosen: "short", "medium", "long", or "off" (or "pending" for singletons)
	// Stopping reason: "singleton" (single terminal), "time_limit", "iteration_limit" (maxIter reached),
	// or "no_improvement" (stagnated after maxRestarts restarts)
	std::string termination;
};

// Run an independent search over an immutable, prepared single-root problem.
// Initial seeds may be supplied as 0-based groups, packed big-endian linkbits, or both.
SolveResult solveProblem(std::shared_ptr<const ProblemData> problem, const AlgorithmParameters & options,
	const std::vector<std::vector<std::vector<int>>> & seeds = {},
	const std::vector<std::vector<uint8_t>> & seedLinkBits = {},
	bool allowInfeasible = false, bool verbose = false, std::ostream & log = std::cout);
