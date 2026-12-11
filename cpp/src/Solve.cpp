#include "Solve.h"
#include "Genetic.h"

DecodedSolution SolutionEntry::decode() const
{
	DecodedSolution out;
	if (!linkBits.empty() && problemData)
	{
		const LinkBits bits = LinkBits::unpackBigEndian(linkBits.data(), linkBits.size(), nbLinkBits);
		out.groups = decodeGroupsFromLinkBits(*problemData, bits, &out.groupRoots);
	}
	else
	{
		out.groups = directGroups;
		out.groupRoots = directGroupRoots;
	}
	if (problemData)
		out.ringSplits = computeRingSplits(*problemData, out.groups, &out.groupRoots);
	return out;
}

std::vector<std::vector<int>> SolutionEntry::groups() const
{
	if (!linkBits.empty() && problemData)
	{
		const LinkBits bits = LinkBits::unpackBigEndian(linkBits.data(), linkBits.size(), nbLinkBits);
		return decodeGroupsFromLinkBits(*problemData, bits);
	}
	return directGroups;
}

std::vector<RootPair> SolutionEntry::groupRoots() const
{
	if (!linkBits.empty() && problemData)
	{
		const LinkBits bits = LinkBits::unpackBigEndian(linkBits.data(), linkBits.size(), nbLinkBits);
		std::vector<RootPair> roots;
		decodeGroupsFromLinkBits(*problemData, bits, &roots);
		return roots;
	}
	return directGroupRoots;
}

std::vector<int> SolutionEntry::ringSplits() const
{
	if (!problemData) return {};
	return decode().ringSplits;
}

SolveResult solveProblem(std::shared_ptr<const ProblemData> problem, const AlgorithmParameters & options,
	const std::vector<std::vector<std::vector<int>>> & seeds,
	const std::vector<std::vector<uint8_t>> & seedLinkBits,
	bool allowInfeasible, bool verbose, std::ostream & log)
{
	Params params(problem, options, verbose, log);
	Genetic solver(params);
	for (const auto & groups : seeds)
		solver.population.addIndividual(Individual(params, groups, allowInfeasible), false);
	for (const auto & bits : seedLinkBits)
		solver.population.addIndividual(Individual(params, bits.data(), bits.size(), allowInfeasible), false);
	solver.run();
	Individual * best = solver.population.resultCandidate();
	if (!best) throw std::logic_error("The search produced no candidate.");
	best->ensureCrossings(params);

	auto makeEntryFromIndiv = [&](const Individual & individual) {
		SolutionEntry entry;
		entry.length = individual.eval.length;
		entry.blockage = individual.computeBlockage(params);
		entry.problemData = problem;
		if (individual.eval.isSearchFeasible && !individual.linkBits.empty())
		{
			entry.linkBits = individual.linkBits.packBigEndian();
			entry.nbLinkBits = individual.linkBits.nBits;
		}
		else
		{
			entry.directGroups = individual.groups(params);
			entry.directGroupRoots = individual.groupRoots(params);
		}
		return entry;
	};
	auto makeEntryFromPool = [&](const PoolRecord & record) {
		SolutionEntry entry;
		entry.length = record.length;
		entry.blockage = record.blockage;
		entry.problemData = problem;
		entry.linkBits = record.linkBits.packBigEndian();
		entry.nbLinkBits = record.linkBits.nBits;
		return entry;
	};

	const auto & eval = best->eval;
	SolveResult result;
	result.best = makeEntryFromIndiv(*best);
	result.feasible = eval.isFeasible;
	result.loadViolation = eval.loadViolation;
	result.feedersShortfall = problem->feedersPerGroup() * eval.groupsShortfall;
	result.rootFeedersViolation = eval.rootFeedersViolation;
	result.rootLoadViolation = eval.rootLoadViolation;
	result.unavailable = eval.nbUnavailable;
	result.crossings = eval.nbCrossings;
	result.activeTime = solver.activeTime;
	result.discoveryTime = best->discoveryTime;
	result.discoveryIter = best->discoveryIter;
	result.discoveryRestart = best->discoveryRestart;
	result.nbRestarts = solver.population.nbRestarts;
	result.nbIterations = solver.nbIterations;
	result.tuning = solver.population.tuning;
	result.termination = solver.termination;
	const auto & pool = solver.population.getFeasiblePool();
	result.pool.reserve(pool.size());
	for (const PoolRecord & record : pool)
		result.pool.push_back(makeEntryFromPool(record));
	return result;
}
