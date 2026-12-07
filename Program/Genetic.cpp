#include "Genetic.h"
#include <cstring>

void Genetic::run()
{	
	if (params.nbTerminals == 1)
	{
		population.addIndividual(Individual(params, {{0}}, true), false);
		termination = "singleton";
		return;
	}
	if (params.ap.numThreads > 1)
	{
		runParallel();
		return;
	}

	/* INITIAL POPULATION */
	population.generatePopulation();

	int nbIter;
	int nbIterNonProd = 1;
	if (params.verbose) params.log() << "----- STARTING GENETIC ALGORITHM" << std::endl;
	for (nbIter = 0 ; nbIterNonProd <= params.ap.nbIter && (params.ap.timeLimit == 0 || params.elapsedSeconds() < params.ap.timeLimit) ; nbIter++)
	{	
		/* SELECTION AND CROSSOVER */
		crossoverOX(offspring, population.getBinaryTournament(), population.getBinaryTournament(), params, split, false);

		/* LOCAL SEARCH */
		localSearch.run(offspring, params.penalties);
		bool isNewBest = population.addIndividual(offspring,true);
		isNewBest = (population.repairCrossings(offspring) || isNewBest);
		if (!offspring.eval.isSearchFeasible && params.ran()%2 == 0) // Repair half of the solutions in case of infeasibility
		{
			localSearch.run(offspring, params.penalties.scaled(10.));
			if (offspring.eval.isSearchFeasible)
			{
				isNewBest = (population.addIndividual(offspring,false) || isNewBest);
				isNewBest = (population.repairCrossings(offspring) || isNewBest);
			}
		}

		/* TRACKING THE NUMBER OF ITERATIONS SINCE LAST SOLUTION IMPROVEMENT */
		if (isNewBest) nbIterNonProd = 1;
		else nbIterNonProd ++ ;

		/* DIVERSIFICATION, PENALTY MANAGEMENT AND TRACES */
		if (nbIter % params.ap.nbIterPenaltyManagement == 0) population.managePenalties();
		if (nbIter % params.ap.nbIterTraces == 0) population.printState(nbIter, nbIterNonProd);

		/* FOR TESTS INVOLVING SUCCESSIVE RUNS UNTIL A TIME LIMIT: WE RESET THE ALGORITHM/POPULATION EACH TIME maxIterNonProd IS ATTAINED*/
		if (params.ap.timeLimit != 0 && nbIterNonProd == params.ap.nbIter)
		{
			population.restart();
			nbIterNonProd = 1;
		}
	}
	if (nbIterNonProd <= params.ap.nbIter) termination = "time_limit";
	if (params.verbose) params.log() << "----- GENETIC ALGORITHM FINISHED AFTER " << nbIter << " ITERATIONS. TIME SPENT: " << params.elapsedSeconds() << std::endl;
}

void Genetic::crossoverOX(Individual & result, const Individual & parent1, const Individual & parent2, Params & params, Split & split, bool evaluate)
{
	// Frequency table to track the terminals which have been already inserted
	const int T = params.nbTerminals;
	uint8_t freqStack[512];
	std::vector < uint8_t > freqHeap;
	uint8_t * freqTerminal = freqStack;
	if (T + 1 <= 512)
		std::memset(freqStack, 0, size_t(T + 1));
	else
	{
		freqHeap.assign(size_t(T + 1), 0);
		freqTerminal = freqHeap.data();
	}

	// Picking the beginning and end of the crossover zone
	std::uniform_int_distribution<> distr(0, T - 1);
	int start = distr(params.ran);
	int end = distr(params.ran);

	// Avoid that start and end coincide by accident
	while (end == start) end = distr(params.ran);

	// Copy from start to end
	const int stop = (end + 1 == T) ? 0 : end + 1;
	int j = start;
	do
	{
		const int t = parent1.chromT[j];
		result.chromT[j] = t;
		freqTerminal[t] = 1;
		if (++j == T) j = 0;
	}
	while (j != stop);

	// Fill the remaining elements in the order given by the second parent
	int p = stop;
	for (int i = 0; i < T; i++)
	{
		const int temp = parent2.chromT[p];
		if (!freqTerminal[temp])
		{
			result.chromT[j] = temp;
			if (++j == T) j = 0;
		}
		if (++p == T) p = 0;
	}

	// Complete the individual with the Split algorithm
	split.generalSplit(result, parent1.eval.nbGroups, evaluate);
}

Genetic::Genetic(Params & params) : 
	params(params), 
	split(params),
	localSearch(params),
	population(params,this->split,this->localSearch),
	offspring(params){}
