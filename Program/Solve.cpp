#include "Solve.h"
#include "Genetic.h"

SolveResult solveProblem(std::shared_ptr<const ProblemData> problem, const AlgorithmParameters & options,
	const std::vector<std::vector<std::vector<int>>> & seeds, bool allowInfeasible, bool verbose, std::ostream & log)
{
	Params params(std::move(problem), options, verbose, log);
	Genetic solver(params);
	for (const auto & groups : seeds)
		solver.population.addIndividual(Individual(params, groups, allowInfeasible), false);
	solver.run();
	const Individual * best = solver.population.resultCandidate();
	if (!best) throw std::logic_error("The search produced no candidate.");
	auto entry = [&](const Individual & individual) {
		return SolutionEntry{individual.groups(params), individual.ringSplits, individual.eval.length, individual.eval.blockage};
	};
	const auto & eval = best->eval;
	SolveResult result{entry(*best), {}, eval.isFeasible, eval.loadViolation, eval.groupsShortfall,
		eval.nbUnavailable, eval.nbCrossings, params.elapsedSeconds(), best->discoveryTime, solver.termination};
	for (const auto * member : solver.population.getFeasiblePool()) result.pool.push_back(entry(*member));
	return result;
}
