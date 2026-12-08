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
		crossoverSREX(offspring, population.getBinaryTournament(), population.getBinaryTournament(), params);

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

// Selective Route Exchange (SREX) crossover (Nagata & Kobayashi 2010; Wouda, Lan & Kool 2024 / PyVRP):
// exchanges overlapping route subsets between parent1 and parent2 and repairs unvisited terminals by
// greedy cheapest insertion, avoiding any single-origin giant-tour ordering across routes.
void Genetic::crossoverSREX(Individual & result, const Individual & parent1, const Individual & parent2, Params & params)
{
	const ProblemData & data = params.d();
	const int T = params.nbTerminals;
	const double linkPenalty = params.penalties.link;
	const double loadPenaltyW = params.penalties.load;
	const double groupLoadMax = data.groupLoadMax;
	const double groupLoadMin = data.groupLoadMin;
	auto loadPenalty = [&](double load) {
		return (std::max<double>(0., load - groupLoadMax) + (load > 0. ? std::max<double>(0., groupLoadMin - load) : 0.)) * loadPenaltyW;
	};

	std::vector<int> routesA, routesB;
	routesA.reserve(params.maxGroups);
	routesB.reserve(params.maxGroups);
	for (int r = 0; r < (int)parent1.chromR.size(); r++)
		if (!parent1.chromR[r].empty()) routesA.push_back(r);
	for (int r = 0; r < (int)parent2.chromR.size(); r++)
		if (!parent2.chromR[r].empty()) routesB.push_back(r);

	const int mA = (int)routesA.size();
	const int mB = (int)routesB.size();
	result.eval = EvalIndiv{};
	for (auto & r : result.chromR) r.clear();

	if (mA == 0 || mB == 0)
	{
		const Individual & src = (mA > 0) ? parent1 : parent2;
		result.chromR = src.chromR;
		return;
	}

	// Single-route degenerate case: direct OX on the sole route
	if (mA == 1 && mB == 1)
	{
		const auto & seqA = parent1.chromR[routesA[0]];
		const auto & seqB = parent2.chromR[routesB[0]];
		std::vector<uint8_t> used(size_t(T + 1), 0);
		std::uniform_int_distribution<> distr(0, T - 1);
		int start = distr(params.ran);
		int end = distr(params.ran);
		while (end == start) end = distr(params.ran);
		auto & out = result.chromR[0];
		out.resize(size_t(T));
		const int stop = (end + 1 == T) ? 0 : end + 1;
		int j = start;
		do
		{
			const int t = seqA[size_t(j)];
			out[size_t(j)] = t;
			used[size_t(t)] = 1;
			if (++j == T) j = 0;
		}
		while (j != stop);
		int p = stop;
		for (int i = 0; i < T; i++)
		{
			const int t = seqB[size_t(p)];
			if (!used[size_t(t)])
			{
				out[size_t(j)] = t;
				if (++j == T) j = 0;
			}
			if (++p == T) p = 0;
		}
		return;
	}

	const int minM = std::min(mA, mB);
	const int k = (minM > 1) ? (1 + int(params.ran() % unsigned(minM - 1))) : 1;

	std::vector<uint8_t> inSA(size_t(mA), 0), inSB(size_t(mB), 0);
	std::vector<uint8_t> termInSA(size_t(T + 1), 0), termInSB(size_t(T + 1), 0);

	auto markTerms = [](const std::vector<int> & seq, std::vector<uint8_t> & mask) {
		for (int t : seq) mask[size_t(t)] = 1;
	};
	auto pickBestOverlap = [&](const std::vector<int> & routeIdx, const std::vector<uint8_t> & used,
		const std::vector<std::vector<int>> & chromR, const std::vector<uint8_t> & targetMask) {
		int best = -1, bestOv = -1, ties = 0;
		for (int idx = 0; idx < (int)routeIdx.size(); idx++)
		{
			if (used[size_t(idx)]) continue;
			int ov = 0;
			for (int t : chromR[size_t(routeIdx[size_t(idx)])]) ov += targetMask[size_t(t)];
			if (ov > bestOv)
			{
				bestOv = ov;
				best = idx;
				ties = 1;
			}
			else if (ov == bestOv && (params.ran() % unsigned(++ties)) == 0)
			{
				best = idx;
			}
		}
		return best;
	};

	const int a0 = int(params.ran() % unsigned(mA));
	inSA[size_t(a0)] = 1;
	markTerms(parent1.chromR[size_t(routesA[size_t(a0)])], termInSA);

	for (int step = 0; step < k; step++)
	{
		const int b = pickBestOverlap(routesB, inSB, parent2.chromR, termInSA);
		inSB[size_t(b)] = 1;
		markTerms(parent2.chromR[size_t(routesB[size_t(b)])], termInSB);
		if (step + 1 < k)
		{
			const int a = pickBestOverlap(routesA, inSA, parent1.chromR, termInSB);
			inSA[size_t(a)] = 1;
			markTerms(parent1.chromR[size_t(routesA[size_t(a)])], termInSA);
		}
	}

	auto buildCandidate = [&](bool keepSBIntact) {
		std::vector<std::vector<int>> cand;
		cand.reserve(size_t(params.maxGroups));
		std::vector<uint8_t> visited(size_t(T + 1), 0);

		auto addIntact = [&](const std::vector<int> & seq) {
			cand.push_back(seq);
			for (int t : seq) visited[size_t(t)] = 1;
		};
		auto addFiltered = [&](const std::vector<int> & seq) {
			std::vector<int> filtered;
			filtered.reserve(seq.size());
			for (int t : seq)
			{
				if (!visited[size_t(t)])
				{
					filtered.push_back(t);
					visited[size_t(t)] = 1;
				}
			}
			if (!filtered.empty()) cand.push_back(std::move(filtered));
		};

		if (keepSBIntact)
		{
			for (int i = 0; i < mB; i++)
				if (inSB[size_t(i)]) addIntact(parent2.chromR[size_t(routesB[size_t(i)])]);
			for (int i = 0; i < mA; i++)
				if (!inSA[size_t(i)]) addFiltered(parent1.chromR[size_t(routesA[size_t(i)])]);
		}
		else
		{
			for (int i = 0; i < mA; i++)
				if (!inSA[size_t(i)]) addIntact(parent1.chromR[size_t(routesA[size_t(i)])]);
			for (int i = 0; i < mB; i++)
				if (inSB[size_t(i)]) addFiltered(parent2.chromR[size_t(routesB[size_t(i)])]);
		}

		// Respect maxGroups by releasing the shortest excess routes back into the repair pool
		while ((int)cand.size() > params.maxGroups)
		{
			int smallest = 0;
			for (int r = 1; r < (int)cand.size(); r++)
				if (cand[size_t(r)].size() < cand[size_t(smallest)].size()) smallest = r;
			for (int t : cand[size_t(smallest)]) visited[size_t(t)] = 0;
			cand.erase(cand.begin() + smallest);
		}

		std::vector<int> unvisited;
		for (int t = 1; t <= T; t++)
			if (!visited[size_t(t)]) unvisited.push_back(t);
		std::shuffle(unvisited.begin(), unvisited.end(), params.ran);

		std::vector<double> candLoad(cand.size(), 0.);
		std::vector<double> candFeeder(cand.size(), 0.);
		for (size_t r = 0; r < cand.size(); r++)
		{
			double ld = 0.;
			for (int t : cand[r]) ld += data.inflow[size_t(t)];
			candLoad[r] = ld;
			candFeeder[r] = groupFeederCost(data, cand[r].front(), cand[r].back(), (int)cand[r].size(), linkPenalty);
		}

		// Greedy cheapest insertion of unvisited terminals
		for (int u : unvisited)
		{
			const double uInflow = data.inflow[size_t(u)];
			double bestDelta = std::numeric_limits<double>::infinity();
			int bestRoute = -1;
			int bestPos = 0;

			for (int r = 0; r < (int)cand.size(); r++)
			{
				const auto & seq = cand[size_t(r)];
				const int len = (int)seq.size();
				const double ldDelta = loadPenalty(candLoad[size_t(r)] + uInflow) - loadPenalty(candLoad[size_t(r)]);
				const double oldFeeder = candFeeder[size_t(r)];
				for (int pos = 0; pos <= len; pos++)
				{
					const int prev = (pos == 0) ? 0 : seq[size_t(pos - 1)];
					const int next = (pos == len) ? 0 : seq[size_t(pos)];
					double delta = params.pairCost(prev, u, linkPenalty) + params.pairCost(u, next, linkPenalty)
						- params.pairCost(prev, next, linkPenalty) + ldDelta;
					if (pos == 0 || pos == len)
					{
						const int newFirst = (pos == 0) ? u : seq.front();
						const int newLast = (pos == len) ? u : seq.back();
						delta += groupFeederCost(data, newFirst, newLast, len + 1, linkPenalty) - oldFeeder;
					}
					if (delta < bestDelta)
					{
						bestDelta = delta;
						bestRoute = r;
						bestPos = pos;
					}
				}
			}

			if ((int)cand.size() < params.maxGroups)
			{
				double newDelta = groupFeederCost(data, u, u, 1, linkPenalty) + loadPenalty(uInflow);
				if ((int)cand.size() < data.groupsMin) newDelta -= params.penalties.groups;
				if (newDelta < bestDelta)
				{
					bestDelta = newDelta;
					bestRoute = (int)cand.size();
					bestPos = 0;
				}
			}

			if (bestRoute == (int)cand.size())
			{
				cand.push_back({u});
				candLoad.push_back(uInflow);
				candFeeder.push_back(groupFeederCost(data, u, u, 1, linkPenalty));
			}
			else
			{
				auto & seq = cand[size_t(bestRoute)];
				seq.insert(seq.begin() + bestPos, u);
				candLoad[size_t(bestRoute)] += uInflow;
				candFeeder[size_t(bestRoute)] = groupFeederCost(data, seq.front(), seq.back(), (int)seq.size(), linkPenalty);
			}
		}

		double totalCost = std::max<int>(0, data.groupsMin - (int)cand.size()) * params.penalties.groups;
		for (size_t r = 0; r < cand.size(); r++)
		{
			const auto & seq = cand[r];
			totalCost += candFeeder[r] + loadPenalty(candLoad[r]);
			for (size_t i = 1; i < seq.size(); i++)
				totalCost += params.pairCost(seq[i - 1], seq[i], linkPenalty);
		}
		return std::make_pair(totalCost, std::move(cand));
	};

	auto cand1 = buildCandidate(true);
	auto cand2 = buildCandidate(false);
	auto & winner = (cand1.first <= cand2.first) ? cand1.second : cand2.second;
	for (size_t r = 0; r < winner.size(); r++)
		result.chromR[r] = std::move(winner[r]);
}

Genetic::Genetic(Params & params) : 
	params(params), 
	split(params),
	localSearch(params),
	population(params,this->split,this->localSearch),
	offspring(params){}
