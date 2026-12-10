#include "Genetic.h"
#include <cstring>

void Genetic::run()
{	
	if (params.nbTerminals == 1)
	{
		population.addIndividual(Individual(params, {{0}}, true), false);
		population.decideTuning(0., 1, 0.);
		termination = "singleton";
		activeTime = params.activeSeconds();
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
	int nbIterNoImprovement = 1;
	if (params.verbose) params.log() << "----- STARTING GENETIC ALGORITHM" << std::endl;
	for (nbIter = 0;
		nbIterNoImprovement <= params.ap.nbIterNoImprovement
		&& (params.ap.maxIter == 0 || nbIter < params.ap.maxIter)
		&& !params.isTimeUp();
		nbIter++)
	{	
		population.iterInRestart++;

		/* SELECTION AND CROSSOVER */
		crossoverSREX(offspring, population.getBinaryTournament(), population.getBinaryTournament(), params, srexScratch);

		/* LOCAL SEARCH */
		localSearch.run(offspring, params.penalties);
		bool isNewBest = population.addIndividual(offspring,true);
		isNewBest = (population.repairCrossings(offspring) || isNewBest);
		if (!offspring.eval.isSearchFeasible && params.ran()%2 == 0) // Repair half of the solutions in case of infeasibility
		{
			if (localSearch.repairInfeasible(offspring, params.infeasibleRepairPenalties(params.penalties)))
			{
				isNewBest = (population.addIndividual(offspring,false) || isNewBest);
				isNewBest = (population.repairCrossings(offspring) || isNewBest);
			}
		}

		/* TRACKING THE NUMBER OF ITERATIONS SINCE LAST SOLUTION IMPROVEMENT */
		if (isNewBest) nbIterNoImprovement = 1;
		else nbIterNoImprovement++;

		/* DIVERSIFICATION, PENALTY MANAGEMENT AND TRACES */
		if (nbIter % params.ap.nbIterPenaltyManagement == 0) population.managePenalties();
		if (nbIter % params.ap.nbIterTraces == 0) population.printState(nbIter, nbIterNoImprovement);

		/* RESTART ON STAGNATION WHILE RESTARTS REMAIN AND ITERATION BUDGET IS NOT EXHAUSTED */
		if (nbIterNoImprovement > params.ap.nbIterNoImprovement
			&& (params.ap.maxRestarts < 0 || population.nbRestarts < params.ap.maxRestarts)
			&& (params.ap.maxIter == 0 || nbIter + 1 < params.ap.maxIter))
		{
			population.nbRestarts++;
			population.iterInRestart = 0;
			population.restart();
			nbIterNoImprovement = 1;
		}
	}
	nbIterations = nbIter;
	activeTime = params.activeSeconds();
	if (params.isTimeUp()) termination = "time_limit";
	else if (params.ap.maxIter > 0 && nbIter >= params.ap.maxIter) termination = "iteration_limit";
	else termination = "no_improvement";
	if (params.verbose) params.log() << "----- GENETIC ALGORITHM FINISHED AFTER " << nbIter << " ITERATIONS. TIME SPENT: " << activeTime << std::endl;
}

// Selective Route Exchange (SREX) crossover (Nagata & Kobayashi 2010; Wouda, Lan & Kool 2024 / PyVRP):
// exchanges overlapping route subsets between parent1 and parent2 and repairs unvisited terminals by
// greedy cheapest insertion, avoiding any single-origin giant-tour ordering across routes.
void Genetic::crossoverSREX(Individual & result, const Individual & parent1, const Individual & parent2, Params & params)
{
	SREXScratch scratch;
	crossoverSREX(result, parent1, parent2, params, scratch);
}

void Genetic::crossoverSREX(Individual & result, const Individual & parent1, const Individual & parent2, Params & params, SREXScratch & scratch)
{
	const ProblemData & data = params.d();
	const int T = params.nbTerminals;
	const int R = data.nbRoots;
	const bool hasRootBounds = data.hasRootBounds;
	const double linkPenalty = params.penalties.link;
	const double loadPenaltyW = params.penalties.load;
	const double groupLoadMax = data.groupLoadMax;
	const double groupLoadMin = data.groupLoadMin;
	auto loadPenalty = [&](double load) {
		return (std::max<double>(0., load - groupLoadMax) + (load > 0. ? std::max<double>(0., groupLoadMin - load) : 0.)) * loadPenaltyW;
	};
	auto routeFeeder = [&](int first, int last, int len, RootPair roots) {
		return hasRootBounds
			? groupFeederCostForRoots(data, first, last, len, roots, linkPenalty)
			: groupFeederCost(data, first, last, len, linkPenalty);
	};
	RootLoads & rootLoads = scratch.rootLoads;
	auto rootPenalty = [&] { return params.penalties.groups * rootLoads.feederViolation(data) + loadPenaltyW * rootLoads.overflow(data); };
	// Change of the root penalties, from rootBefore, if a route at roots went from oldLoad to newLoad (0 when empty)
	auto rootPenaltyDelta = [&](double rootBefore, RootPair roots, double oldLoad, double newLoad) {
		if (oldLoad > 0.) rootLoads.add(data, roots, oldLoad, -1);
		rootLoads.add(data, roots, newLoad, 1);
		const double delta = rootPenalty() - rootBefore;
		rootLoads.add(data, roots, newLoad, -1);
		if (oldLoad > 0.) rootLoads.add(data, roots, oldLoad, 1);
		return delta;
	};

	auto & routesA = scratch.routesA;
	auto & routesB = scratch.routesB;
	routesA.clear();
	routesB.clear();
	for (int r = 0; r < (int)parent1.chromR.size(); r++)
		if (!parent1.chromR[r].empty()) routesA.push_back(r);
	for (int r = 0; r < (int)parent2.chromR.size(); r++)
		if (!parent2.chromR[r].empty()) routesB.push_back(r);

	const int mA = (int)routesA.size();
	const int mB = (int)routesB.size();
	if ((int)result.chromR.size() != params.maxGroups) result.chromR.resize(size_t(params.maxGroups));
	for (auto & r : result.chromR) r.clear();
	if (hasRootBounds && (int)result.chromRoot.size() != params.maxGroups) result.chromRoot.resize(size_t(params.maxGroups));
	result.eval = EvalIndiv();

	if (mA == 0 || mB == 0)
	{
		const Individual & src = (mA > 0) ? parent1 : parent2;
		result.chromR = src.chromR;
		if (hasRootBounds) result.chromRoot = src.chromRoot;
		return;
	}

	// Single-route degenerate case: direct OX on the sole route
	if (mA == 1 && mB == 1)
	{
		const auto & seqA = parent1.chromR[routesA[0]];
		const auto & seqB = parent2.chromR[routesB[0]];
		if (hasRootBounds) result.chromRoot[0] = parent1.chromRoot[routesA[0]];
		auto & used = scratch.visited;
		used.assign(size_t(T + 1), 0);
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

	auto & inSA = scratch.inSA;
	auto & inSB = scratch.inSB;
	auto & termInSA = scratch.termInSA;
	auto & termInSB = scratch.termInSB;
	inSA.assign(size_t(mA), 0);
	inSB.assign(size_t(mB), 0);
	termInSA.assign(size_t(T + 1), 0);
	termInSB.assign(size_t(T + 1), 0);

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

	auto buildCandidate = [&](int slot, bool keepSBIntact) -> double {
		auto & cand = scratch.cand[slot];
		auto & candRoot = scratch.candRoot[slot];
		int nCand = 0;
		auto ensureSlot = [&]() -> std::vector<int> & {
			if (nCand == (int)cand.size()) cand.emplace_back();
			cand[size_t(nCand)].clear();
			return cand[size_t(nCand)];
		};
		candRoot.clear();
		auto & visited = scratch.visited;
		visited.assign(size_t(T + 1), 0);

		auto addIntact = [&](const std::vector<int> & seq, RootPair rootId) {
			auto & dst = ensureSlot();
			dst.assign(seq.begin(), seq.end());
			candRoot.push_back(rootId);
			nCand++;
			for (int t : seq) visited[size_t(t)] = 1;
		};
		auto addFiltered = [&](const std::vector<int> & seq, RootPair rootId) {
			auto & dst = ensureSlot();
			for (int t : seq)
			{
				if (!visited[size_t(t)])
				{
					dst.push_back(t);
					visited[size_t(t)] = 1;
				}
			}
			if (!dst.empty())
			{
				candRoot.push_back(rootId);
				nCand++;
			}
		};

		if (keepSBIntact)
		{
			for (int i = 0; i < mB; i++)
				if (inSB[size_t(i)])
				{
					const int idx = routesB[size_t(i)];
					addIntact(parent2.chromR[size_t(idx)], hasRootBounds ? parent2.chromRoot[size_t(idx)] : RootPair());
				}
			for (int i = 0; i < mA; i++)
				if (!inSA[size_t(i)])
				{
					const int idx = routesA[size_t(i)];
					addFiltered(parent1.chromR[size_t(idx)], hasRootBounds ? parent1.chromRoot[size_t(idx)] : RootPair());
				}
		}
		else
		{
			for (int i = 0; i < mA; i++)
				if (!inSA[size_t(i)])
				{
					const int idx = routesA[size_t(i)];
					addIntact(parent1.chromR[size_t(idx)], hasRootBounds ? parent1.chromRoot[size_t(idx)] : RootPair());
				}
			for (int i = 0; i < mB; i++)
				if (inSB[size_t(i)])
				{
					const int idx = routesB[size_t(i)];
					addFiltered(parent2.chromR[size_t(idx)], hasRootBounds ? parent2.chromRoot[size_t(idx)] : RootPair());
				}
		}

		// Respect maxGroups by releasing the shortest excess routes back into the repair pool
		while (nCand > params.maxGroups)
		{
			int smallest = 0;
			for (int r = 1; r < nCand; r++)
				if (cand[size_t(r)].size() < cand[size_t(smallest)].size()) smallest = r;
			for (int t : cand[size_t(smallest)]) visited[size_t(t)] = 0;
			if (smallest != nCand - 1)
			{
				std::swap(cand[size_t(smallest)], cand[size_t(nCand - 1)]);
				std::swap(candRoot[size_t(smallest)], candRoot[size_t(nCand - 1)]);
			}
			candRoot.pop_back();
			nCand--;
		}

		auto & unvisited = scratch.unvisited;
		unvisited.clear();
		for (int t = 1; t <= T; t++)
			if (!visited[size_t(t)]) unvisited.push_back(t);
		std::shuffle(unvisited.begin(), unvisited.end(), params.ran);

		auto & candLoad = scratch.candLoad;
		auto & candFeeder = scratch.candFeeder;
		candLoad.resize(size_t(nCand));
		candFeeder.resize(size_t(nCand));
		if (hasRootBounds) rootLoads.reset(R);
		for (int r = 0; r < nCand; r++)
		{
			double ld = 0.;
			for (int t : cand[size_t(r)]) ld += data.inflow[size_t(t)];
			candLoad[size_t(r)] = ld;
			candFeeder[size_t(r)] = routeFeeder(cand[size_t(r)].front(), cand[size_t(r)].back(), (int)cand[size_t(r)].size(), candRoot[size_t(r)]);
			if (hasRootBounds) rootLoads.add(data, candRoot[size_t(r)], ld, 1);
		}

		// Greedy cheapest insertion of unvisited terminals
		for (int u : unvisited)
		{
			const double uInflow = data.inflow[size_t(u)];
			double bestDelta = std::numeric_limits<double>::infinity();
			int bestRoute = -1;
			int bestPos = 0;
			int bestNewRoot = 0;
			const double rootBefore = hasRootBounds ? rootPenalty() : 0.;

			for (int r = 0; r < nCand; r++)
			{
				const auto & seq = cand[size_t(r)];
				const int len = (int)seq.size();
				const RootPair rootId = candRoot[size_t(r)];
				double ldDelta = loadPenalty(candLoad[size_t(r)] + uInflow) - loadPenalty(candLoad[size_t(r)]);
				if (hasRootBounds) ldDelta += rootPenaltyDelta(rootBefore, rootId, candLoad[size_t(r)], candLoad[size_t(r)] + uInflow);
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
						delta += routeFeeder(newFirst, newLast, len + 1, rootId) - oldFeeder;
					}
					if (delta < bestDelta)
					{
						bestDelta = delta;
						bestRoute = r;
						bestPos = pos;
					}
				}
			}

			if (nCand < params.maxGroups)
			{
				const int nRootsTry = hasRootBounds ? R : 1;
				for (int rIdx = 0; rIdx < nRootsTry; rIdx++)
				{
					double newDelta = routeFeeder(u, u, 1, {rIdx, rIdx}) + loadPenalty(uInflow);
					if (nCand < data.groupsMin) newDelta -= params.penalties.groups;
					if (hasRootBounds) newDelta += rootPenaltyDelta(rootBefore, {rIdx, rIdx}, 0., uInflow);
					if (newDelta < bestDelta)
					{
						bestDelta = newDelta;
						bestRoute = nCand;
						bestPos = 0;
						bestNewRoot = rIdx;
					}
				}
			}

			if (bestRoute == nCand)
			{
				auto & dst = ensureSlot();
				dst.push_back(u);
				candRoot.push_back({bestNewRoot, bestNewRoot});
				candLoad.push_back(uInflow);
				candFeeder.push_back(routeFeeder(u, u, 1, candRoot.back()));
				nCand++;
				if (hasRootBounds) rootLoads.add(data, candRoot.back(), uInflow, 1);
			}
			else
			{
				auto & seq = cand[size_t(bestRoute)];
				const RootPair rootId = candRoot[size_t(bestRoute)];
				seq.insert(seq.begin() + bestPos, u);
				if (hasRootBounds)
				{
					rootLoads.add(data, rootId, candLoad[size_t(bestRoute)], -1);
					rootLoads.add(data, rootId, candLoad[size_t(bestRoute)] + uInflow, 1);
				}
				candLoad[size_t(bestRoute)] += uInflow;
				candFeeder[size_t(bestRoute)] = routeFeeder(seq.front(), seq.back(), (int)seq.size(), rootId);
			}
		}

		double totalCost = std::max<int>(0, data.groupsMin - nCand) * params.penalties.groups;
		if (hasRootBounds) totalCost += rootPenalty();
		for (int r = 0; r < nCand; r++)
		{
			const auto & seq = cand[size_t(r)];
			totalCost += candFeeder[size_t(r)] + loadPenalty(candLoad[size_t(r)]);
			for (size_t i = 1; i < seq.size(); i++)
				totalCost += params.pairCost(seq[i - 1], seq[i], linkPenalty);
		}
		return totalCost;
	};

	const double cost0 = buildCandidate(0, true);
	const double cost1 = buildCandidate(1, false);
	const int win = (cost0 <= cost1) ? 0 : 1;
	const auto & winRoutes = scratch.cand[win];
	const auto & winRoots = scratch.candRoot[win];
	for (size_t r = 0; r < winRoots.size(); r++)
	{
		result.chromR[r].assign(winRoutes[r].begin(), winRoutes[r].end());
		if (hasRootBounds) result.chromRoot[r] = winRoots[r];
	}
}

Genetic::Genetic(Params & params) : 
	params(params), 
	split(params),
	localSearch(params),
	population(params,this->split,this->localSearch),
	offspring(params){}
