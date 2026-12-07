#pragma once

#include "Params.h"

struct SolutionEntry
{
	std::vector<std::vector<int>> groups; // Terminal IDs, starting at the fed end
	std::vector<int> ringSplits;          // Prefix sizes for rings with a specified arm capacity
	double length;
	double blockage;
};

struct SolveResult
{
	SolutionEntry best;
	std::vector<SolutionEntry> pool;
	bool feasible;
	double loadViolation;
	int groupsShortfall, unavailable, crossings;
	double elapsed, discoveryTime;
	std::string termination;
};

// Run an independent search over an immutable, prepared single-root problem.
SolveResult solveProblem(std::shared_ptr<const ProblemData> problem, const AlgorithmParameters & options,
	const std::vector<std::vector<std::vector<int>>> & seeds = {}, bool allowInfeasible = false,
	bool verbose = false, std::ostream & log = std::cout);
