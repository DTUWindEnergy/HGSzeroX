// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#include "Population.h"
#include <algorithm>
#include <tuple>
#include <format>
#include <limits>
#include <stdexcept>

int ProximityTable::acquire()
{
	if (freeSlots.empty()) grow(std::max(2 * capacity, 8));
	const int slot = freeSlots.back();
	freeSlots.pop_back();
	nNearest[size_t(slot)] = 0;
	isStale[size_t(slot)] = 1;
	members.push_back(slot);
	return slot;
}

void ProximityTable::link(int a, int b, double distance)
{
	distances[size_t(a) * size_t(capacity) + size_t(b)] = distance;
	distances[size_t(b) * size_t(capacity) + size_t(a)] = distance;
	offer(a, b, distance);
	offer(b, a, distance);
}

void ProximityTable::offer(int a, int b, double distance)
{
	Neighbor * near = &nearest[size_t(a) * size_t(nClose)];
	int & n = nNearest[size_t(a)];
	if (n == nClose && !(distance < near[n - 1].distance)) return;
	int i = (n < nClose) ? n++ : n - 1;
	for (; i > 0 && near[i - 1].distance > distance; i--) near[i] = near[i - 1];
	near[i] = { distance, b };
	isStale[size_t(a)] = 1;
}

void ProximityTable::refreshContribution(int slot)
{
	// As averageClosest, whose n nearest are always within those kept when n is nClose
	const int size = std::min<int>(nClose, (int)members.size() - 1);
	const Neighbor * near = &nearest[size_t(slot) * size_t(nClose)];
	double sum = 0.;
	for (int i = 0; i < size; i++) sum += near[i].distance;
	contributions[size_t(slot)] = sum / (double)size;
	isStale[size_t(slot)] = 0;
}

void ProximityTable::release(int slot)
{
	auto it = std::ranges::find(members, slot);
	if (it == members.end()) throw std::logic_error("Releasing a free proximity slot: this should not occur in HGS");
	*it = members.back();
	members.pop_back();
	freeSlots.push_back(slot);

	// The nearest members of the others remain the nearest ones, except where the removed one was among them:
	// it leaves them, and the nearest of the members not among them joins (none if they were all there).
	// Which of equally distant members are kept does not matter: only the distances are read.
	for (const int member : members)
	{
		Neighbor * near = &nearest[size_t(member) * size_t(nClose)];
		int & n = nNearest[size_t(member)];
		Neighbor * removed = std::find_if(near, near + n, [slot](const Neighbor & neighbor) { return neighbor.slot == slot; });
		if (removed == near + n) continue;
		std::copy(removed + 1, near + n, removed);
		n--;
		isStale[size_t(member)] = 1;
		if (n == (int)members.size() - 1) continue;

		const double * row = &distances[size_t(member) * size_t(capacity)];
		Neighbor joining { std::numeric_limits<double>::infinity(), -1 };
		for (const int other : members)
			if (row[other] < joining.distance && other != member
				&& std::none_of(near, near + n, [other](const Neighbor & neighbor) { return neighbor.slot == other; }))
				joining = { row[other], other };
		near[n++] = joining; // No nearer than those kept, which were the nearest
	}
}

void ProximityTable::clear()
{
	members.clear();
	freeSlots.clear();
	for (int slot = capacity - 1; slot >= 0; slot--) freeSlots.push_back(slot);
}

double ProximityTable::averageClosest(int slot, int n) const
{
	const int size = std::min<int>(n, (int)members.size() - 1);
	double result = 0.;
	if (size <= nNearest[size_t(slot)])
	{
		const Neighbor * near = &nearest[size_t(slot) * size_t(nClose)];
		for (int i = 0; i < size; i++) result += near[i].distance;
	}
	else
	{
		std::vector < double > row;
		row.reserve(members.size());
		for (const int other : members)
			if (other != slot) row.push_back(distances[size_t(slot) * size_t(capacity) + size_t(other)]);
		std::partial_sort(row.begin(), row.begin() + size, row.end());
		for (int i = 0; i < size; i++) result += row[size_t(i)];
	}
	return result / (double)size;
}

void ProximityTable::grow(int minCapacity)
{
	const auto oldCapacity = size_t(capacity);
	const auto newCapacity = size_t(minCapacity);
	std::vector < double > newDistances(newCapacity * newCapacity);
	std::vector < Neighbor > newNearest(newCapacity * size_t(nClose));
	for (size_t slot = 0; slot < oldCapacity; slot++)
		std::copy_n(&distances[slot * oldCapacity], oldCapacity, &newDistances[slot * newCapacity]);
	std::ranges::copy(nearest, newNearest.begin());
	distances = std::move(newDistances);
	nearest = std::move(newNearest);
	nNearest.resize(newCapacity, 0);
	contributions.resize(newCapacity, 0.);
	isStale.resize(newCapacity, 1);
	for (int slot = minCapacity - 1; slot >= capacity; slot--) freeSlots.push_back(slot);
	capacity = minCapacity;
}

void Population::decideTuning(double perIndividual, int built, double remainingThreadSeconds)
{
	if (!params.ap.autotune)
	{
		tuning = "off";
		initialSize = 4 * muGiven;
		return;
	}

	// Active solve time of a GA iteration relative to an initial individual, whose local search starts from a
	// random solution (median 0.46, 0.34 to 0.60 by size band, on the measurements above; the decision
	// tolerates errors of 3x either way)
	constexpr double kIterationCostRatio = 0.45;
	constexpr double kShortIterations = 1000.;
	constexpr double kLongIterations = 2500.;

	// GA iterations of the budget left if the population started from 4 * mu individuals
	double iterations = -1.;
	if (params.ap.timeLimit > 0. && perIndividual > 0.)
		iterations = std::max(0., remainingThreadSeconds - std::max(0, 4 * muGiven - built) * perIndividual)
			/ (kIterationCostRatio * perIndividual);
	else if (params.ap.timeLimit > 0. && built == 0)
		iterations = 0.;
	if (params.ap.maxIter > 0) iterations = (iterations < 0.) ? params.ap.maxIter : std::min<double>(iterations, params.ap.maxIter);

	if (iterations < 0. || iterations >= kLongIterations)
	{
		tuning = "long";
		initialSize = 4 * muGiven;
	}
	else if (iterations >= kShortIterations)
	{
		tuning = "medium";
		initialSize = 2 * muGiven;
	}
	else
	{
		tuning = "short";
		params.ap.mu = std::max(2, muGiven / 2);
		params.ap.lambda = std::max(1, params.ap.lambda / 2);
		initialSize = 2 * params.ap.mu;
	}
	if (params.verbose)
		params.log() << "----- AUTOTUNE: " << tuning << " (about " << std::max(0., iterations) << " iterations): mu " << params.ap.mu
			<< ", lambda " << params.ap.lambda << ", " << initialSize << " initial individuals" << std::endl;
}

bool Population::needsMoreInitial(int built) const
{
	if (!params.ap.autotune || built >= 4 * muGiven) return false;
	if (feasibleSubpop.size() >= 2 || bestSolutionOverall.eval.isFeasible) return false;
	return params.ap.timeLimit <= 0. || params.activeSeconds() < 0.25 * params.ap.timeLimit;
}

template < class T >
static Individual * acquireSlot(std::vector < Individual * > & freeIndividuals, T && indiv)
{
	if (!freeIndividuals.empty())
	{
		Individual * slot = freeIndividuals.back();
		freeIndividuals.pop_back();
		if constexpr (std::is_rvalue_reference_v<T &&>) std::swap(*slot, indiv); // Hand recycled buffers back to caller
		else *slot = indiv;
		return slot;
	}
	return new Individual(std::forward<T>(indiv));
}

bool Population::addIndividual(const Individual & indiv, bool updateFeasible)
{
	return addIndividual(acquireSlot(freeIndividuals, indiv), updateFeasible);
}

bool Population::addIndividual(Individual && indiv, bool updateFeasible)
{
	return addIndividual(acquireSlot(freeIndividuals, std::move(indiv)), updateFeasible);
}

bool Population::addIndividual(Individual * myIndividual, bool updateFeasible)
{
	if (updateFeasible)
	{
		listFeasibilityLoad.push(myIndividual->eval.loadViolation == 0. && myIndividual->eval.rootLoadViolation == 0.);
		listFeasibilityGroups.push(myIndividual->eval.groupsShortfall == 0 && myIndividual->eval.rootFeedersViolation == 0);
		listFeasibilityLinks.push(myIndividual->eval.nUnavailable == 0);
	}

	// Find the adequate subpopulation in relation to the individual feasibility
	const bool isSearchFeasible = myIndividual->eval.isSearchFeasible;
	SubPopulation & subpop = isSearchFeasible ? feasibleSubpop : infeasibleSubpop;

	// A copy of a member (same topology) adds nothing to the subpopulation: it would only take a slot and be
	// drawn as a parent. Keeping copies out, unlike HGS-CVRP, also means that no two members are at distance 0,
	// so survivor selection has no clones to remove first. A copy is still recorded as a solution of the run,
	// as a newcomer would be.
	if (std::ranges::any_of(subpop, [&](const Individual * member) { return member->linkBits == myIndividual->linkBits; }))
	{
		if (myIndividual->eval.isFeasible) offerOutput(*myIndividual);
		freeIndividuals.push_back(myIndividual);
		return false;
	}

	if (!isSearchFeasible) stampDiscovery(*myIndividual);
	ProximityTable & proximity = proximityOf(subpop);
	const int slot = proximity.acquire();
	myIndividual->proximitySlot = slot;
	for (const Individual * member : subpop)
		proximity.link(slot, member->proximitySlot, brokenPairsDistance(*myIndividual, *member));

	// Identify the correct location in the subpopulation and insert the individual
	const double eps = params.d().lengthEps;
	int place = (int)subpop.size();
	while (place > 0 && subpop[place - 1]->eval.penalizedCost > myIndividual->eval.penalizedCost - eps) place--;
	subpop.emplace(subpop.begin() + place, myIndividual);
	Diversity & diversity = diversityOf(subpop);
	myIndividual->admission = diversity.nAdmitted++;
	diversity.isContributionsStale = true;
	if (!diversity.isRankingStale)
	{
		for (auto & [key, i] : diversity.ranking)
			if (i >= place) i++;
		diversity.ranking.emplace_back(0., place); // Its contribution comes with the next update
	}

	// Record outputs and best-of-restart before survivor selection may evict and delete myIndividual
	if (myIndividual->eval.isFeasible) offerOutput(*myIndividual);
	else if (isSearchFeasible && !bestSolutionOverall.eval.isFeasible &&
		(!crossingFallback || std::tie(myIndividual->eval.nCrossings, myIndividual->eval.length) <
		std::tie(crossingFallback->eval.nCrossings, crossingFallback->eval.length)))
	{
		crossingFallback = std::make_unique<Individual>(*myIndividual);
		stampDiscovery(*crossingFallback);
	}

	bool isNewBest = false;
	if (isSearchFeasible && (!bestSolutionRestart.eval.isSearchFeasible
		|| myIndividual->eval.penalizedCost < bestSolutionRestart.eval.penalizedCost * (1. - params.ap.minRelImprovement)))
	{
		bestSolutionRestart = *myIndividual; // Copy
		isNewBest = true;
	}

	// Survivor selection (more than one removal only where autotune has just reduced mu and lambda)
	while ((int)subpop.size() > params.ap.mu + params.ap.lambda / 2) removeWorstBiasedFitness(subpop);

	return isNewBest;
}

void Population::stampDiscovery(Individual & indiv) const
{
	indiv.discoveryTime = params.activeSeconds();
	indiv.discoveryIter = iterInRestart;
	indiv.discoveryRestart = nRestarts;
}

void Population::offerOutput(const Individual & indiv)
{
	offerToPool(indiv);
	if (!bestSolutionOverall.eval.isFeasible || indiv.eval.length < bestSolutionOverall.eval.length * (1. - 1.e-12))
	{
		bestSolutionOverall = indiv;
		stampDiscovery(bestSolutionOverall);
	}
}

double Population::outputThreshold() const
{
	// Detours are a small part of the length, so a solution much longer than the best one cannot be
	// shorter than it once detoured: only those within 1% of the best are worth repairing
	double threshold = ((int)feasiblePool.size() >= params.ap.poolSize) ? feasiblePool.back().length : std::numeric_limits<double>::infinity();
	if (bestSolutionOverall.eval.isFeasible) threshold = std::min<double>(threshold, 1.01 * bestSolutionOverall.eval.length);
	return threshold;
}

bool Population::needsCrossingRepair(const Individual & indiv) const
{
	if (!indiv.eval.isSearchFeasible || indiv.eval.nCrossings <= 0 || indiv.eval.length >= outputThreshold())
		return false;
	return !std::ranges::binary_search(repairedCrossingHashes, indiv.linkBits.hash);
}

void Population::recordCrossingRepair(uint64_t linkHash)
{
	auto pos = std::ranges::lower_bound(repairedCrossingHashes, linkHash);
	if (pos == repairedCrossingHashes.end() || *pos != linkHash)
		repairedCrossingHashes.insert(pos, linkHash);
}

bool Population::repairCrossings(const Individual & indiv)
{
	if (!needsCrossingRepair(indiv)) return false;
	recordCrossingRepair(indiv.linkBits.hash);
	Individual repaired = indiv;
	if (!localSearch.repairCrossings(repaired)) return false;
	return addIndividual(repaired, false);
}

double Population::biasedFitness(int i, int d, int n) const
{
	if (n == 1) return 0.;
	const double fitRank = (double)i / (double)(n - 1);
	if (n <= params.ap.nElite) return fitRank; // Elite individuals cannot be smaller than population size
	const double divRank = (double)d / (double)(n - 1);
	return fitRank + (1.0 - (double)params.ap.nElite / (double)n) * divRank;
}

double Population::biasedFitness(const SubPopulation & pop, int i)
{
	const int n = (int)pop.size();
	if (n == 1 || n <= params.ap.nElite) return biasedFitness(i, 0, n);

	// The members before i in the decreasing order of contribution, ties going to lower positions
	const double * contributions = contributionsOf(pop).data();
	const double own = contributions[i];
	int before = 0;
	for (int j = 0; j < i; j++) before += int(contributions[j] >= own);
	for (int j = i + 1; j < n; j++) before += int(contributions[j] > own);
	return biasedFitness(i, before, n);
}

const std::vector < double > & Population::contributionsOf(const SubPopulation & pop)
{
	Diversity & diversity = diversityOf(pop);
	if (diversity.isContributionsStale)
	{
		diversity.contributions.resize(pop.size());
		for (size_t i = 0; i < pop.size(); i++) diversity.contributions[i] = diversity.proximity.contribution(pop[i]->proximitySlot);
		diversity.isContributionsStale = false;
	}
	return diversity.contributions;
}

void Population::updateRanking(SubPopulation & pop)
{
	// Members by decreasing contribution (increasing -contribution), ties by increasing position
	Diversity & diversity = diversityOf(pop);
	std::vector < std::pair < double, int > > & ranking = diversity.ranking;
	if (diversity.isRankingStale)
	{
		ranking.clear();
		for (int i = 0; i < (int)pop.size(); i++)
			ranking.emplace_back(-diversity.proximity.contribution(pop[size_t(i)]->proximitySlot), i);
		std::ranges::sort(ranking);
		diversity.isRankingStale = false;
		return;
	}
	for (auto & [key, i] : ranking) key = -diversity.proximity.contribution(pop[size_t(i)]->proximitySlot);
	for (size_t d = 1; d < ranking.size(); d++)
	{
		const auto entry = ranking[d];
		size_t e = d;
		for (; e > 0 && entry < ranking[e - 1]; e--) ranking[e] = ranking[e - 1];
		ranking[e] = entry;
	}
}

void Population::removeWorstBiasedFitness(SubPopulation & pop)
{
	const int n = (int)pop.size();
	if (n <= 1) throw std::logic_error("Eliminating the best individual: this should not occur in HGS");
	updateRanking(pop);
	Diversity & diversity = diversityOf(pop);
	fitnessBuffer.resize(size_t(n));
	for (int d = 0; d < n; d++)
	{
		const int i = diversity.ranking[size_t(d)].second;
		fitnessBuffer[size_t(i)] = biasedFitness(i, d, n);
	}

	// No clone to remove first, as HGS-CVRP does: addIndividual keeps copies of members out. At least
	// mu + 1 >= 2 members are past their grace period, as only the lambda / 2 newest are within it.
	const long lastAdmission = diversity.nAdmitted - 1;
	const long grace = params.ap.lambda / 2;
	int worst = -1;
	double worstFitness = -std::numeric_limits<double>::infinity();
	for (int i = 1; i < n; i++)
		if (fitnessBuffer[size_t(i)] > worstFitness && lastAdmission - pop[size_t(i)]->admission >= grace)
		{
			worstFitness = fitnessBuffer[size_t(i)];
			worst = i;
		}

	// Only biased fitnesses that are NaN could leave it unset
	if (worst < 0) throw std::logic_error("No individual to eliminate: this should not occur in HGS");

	// Removing the individual and its distances from the population, recycling its slot instead of freeing
	// its internal vectors
	Individual * worstIndividual = pop[size_t(worst)];
	pop.erase(pop.begin() + worst);
	diversity.proximity.release(worstIndividual->proximitySlot);
	worstIndividual->proximitySlot = -1;
	freeIndividuals.push_back(worstIndividual);
	diversity.isContributionsStale = true;
	std::erase_if(diversity.ranking, [worst](const std::pair < double, int > & entry) { return entry.second == worst; });
	for (auto & [key, i] : diversity.ranking)
		if (i > worst) i--;
}

void Population::reset()
{
	if (params.verbose) params.log() << "----- RESET: CREATING A NEW POPULATION -----" << std::endl;
	for (Individual * indiv : feasibleSubpop) { indiv->proximitySlot = -1; freeIndividuals.push_back(indiv); }
	for (Individual * indiv : infeasibleSubpop) { indiv->proximitySlot = -1; freeIndividuals.push_back(indiv); }
	feasibleSubpop.clear();
	infeasibleSubpop.clear();
	for (Diversity * diversity : { &feasibleDiversity, &infeasibleDiversity })
	{
		diversity->proximity.clear();
		diversity->isContributionsStale = true;
		diversity->isRankingStale = true;
	}
	repairedCrossingHashes.clear();
	bestSolutionRestart = Individual(params);
}

void Population::managePenalties()
{
	// Each penalty grows while too few recent individuals satisfy its constraint and shrinks while too
	// many do, within its bounds
	auto adapt = [&](double & penalty, double penaltyMin, double penaltyMax, const FeasibilityWindow & window) {
		const double fractionFeasible = window.fraction();
		if (fractionFeasible < params.ap.targetFeasible - 0.05 && penalty < penaltyMax)
			penalty = std::min<double>(penalty * params.ap.penaltyIncrease, penaltyMax);
		else if (fractionFeasible > params.ap.targetFeasible + 0.05 && penalty > penaltyMin)
			penalty = std::max<double>(penalty * params.ap.penaltyDecrease, penaltyMin);
	};
	adapt(params.penalties.load, params.penaltiesMin.load, params.penaltiesMax.load, listFeasibilityLoad);
	adapt(params.penalties.groups, params.penaltiesMin.groups, params.penaltiesMax.groups, listFeasibilityGroups);
	adapt(params.penalties.link, params.penaltiesMin.link, params.penaltiesMax.link, listFeasibilityLinks);

	// Update the evaluations and reorder the infeasible subpopulation
	for (Individual * indiv : infeasibleSubpop)
		indiv->eval.penalizedCost = indiv->eval.penalized(params.penalties);
	std::ranges::stable_sort(infeasibleSubpop,
		[](const Individual * a, const Individual * b) { return a->eval.penalizedCost < b->eval.penalizedCost; });
	infeasibleDiversity.isContributionsStale = true;
	infeasibleDiversity.isRankingStale = true;
}

const Individual & Population::getBinaryTournament ()
{
	// Picking two individuals with uniform distribution over the union of the feasible and infeasible subpopulations
	std::uniform_int_distribution<> distr(0, feasibleSubpop.size() + infeasibleSubpop.size() - 1);
	int place1 = distr(params.ran);
	int place2 = distr(params.ran);
	const int nFeasible = (int)feasibleSubpop.size();
	auto fitness = [&](int place) {
		return (place >= nFeasible) ? biasedFitness(infeasibleSubpop, place - nFeasible) : biasedFitness(feasibleSubpop, place);
	};
	auto member = [&](int place) {
		return (place >= nFeasible) ? infeasibleSubpop[size_t(place - nFeasible)] : feasibleSubpop[size_t(place)];
	};

	// Keeping the best of the two in terms of biased fitness
	if (fitness(place1) < fitness(place2)) return *member(place1);
	else return *member(place2);
}

const Individual * Population::getBestFeasible ()
{
	if (!feasibleSubpop.empty()) return feasibleSubpop[0] ;
	else return nullptr ;
}

const Individual * Population::getBestInfeasible ()
{
	if (!infeasibleSubpop.empty()) return infeasibleSubpop[0] ;
	else return nullptr ;
}

Individual * Population::resultCandidate()
{
	if (bestSolutionOverall.eval.isFeasible) return &bestSolutionOverall;
	if (crossingFallback) return crossingFallback.get();
	if (!infeasibleSubpop.empty()) return infeasibleSubpop[0];
	return nullptr;
}

const Individual * Population::getBestFound()
{
	if (bestSolutionOverall.eval.isFeasible) return &bestSolutionOverall;
	else return nullptr;
}

const std::vector < PoolRecord > & Population::getFeasiblePool() const
{
	return feasiblePool;
}

void Population::offerToPool(const Individual & indiv)
{
	const double length = indiv.eval.length;
	if ((int)feasiblePool.size() >= params.ap.poolSize && length > feasiblePool.back().length) return;
	if (std::ranges::any_of(feasiblePool, [&](const PoolRecord & member) { return member.linkBits == indiv.linkBits; }))
		return;
	indiv.computeBlockage(params, blockageScratch, rootMaskScratch);
	const std::vector<int> & blockage = blockageScratch;
	const double eps = params.d().lengthEps;
	const int R = params.d().nRoots;
	auto dominates = [eps, R](double lenA, const std::vector<int> & blkA, double lenB, const std::vector<int> & blkB) {
		if (lenA > lenB + eps) return false;
		for (int r = 0; r < R; r++)
			if (blkA[size_t(r)] > blkB[size_t(r)]) return false;
		return true;
	};

	// Members are shorter first, so only those up to the length of indiv may dominate it
	int nDominating = 0;
	for (const PoolRecord & member : feasiblePool)
	{
		if (member.length > length + eps) break;
		if (!dominates(member.length, member.blockage, length, blockage)) continue;
		if (++nDominating > params.ap.poolMaxDominators) return;
	}

	PoolRecord record;
	record.linkBits = indiv.linkBits;
	record.length = length;
	record.blockage = blockage;

	// Inserted after the members of equal length, so that the earlier one comes first
	auto place = std::ranges::upper_bound(feasiblePool, length, {}, &PoolRecord::length);
	feasiblePool.insert(place, std::move(record));

	// Evict members over the limit. The earlier of two equal members counts as dominating the later one.
	std::vector < char > isEvicted(feasiblePool.size(), 0);
	for (size_t i = 0; i < feasiblePool.size(); i++)
	{
		int count = 0;
		for (size_t j = 0; j < feasiblePool.size() && count <= params.ap.poolMaxDominators; j++)
		{
			if (i == j || !dominates(feasiblePool[j].length, feasiblePool[j].blockage, feasiblePool[i].length, feasiblePool[i].blockage)) continue;
			if (dominates(feasiblePool[i].length, feasiblePool[i].blockage, feasiblePool[j].length, feasiblePool[j].blockage) && j > i) continue;
			count++;
		}
		isEvicted[i] = (count > params.ap.poolMaxDominators);
	}
	size_t write = 0;
	for (size_t i = 0; i < feasiblePool.size(); i++)
		if (!isEvicted[i])
		{
			if (write != i) feasiblePool[write] = std::move(feasiblePool[i]);
			write++;
		}
	feasiblePool.resize(std::min(write, size_t(params.ap.poolSize)));
}

void Population::printState(int nIter, int nIterNoImprovement)
{
	if (params.verbose)
	{
		std::string trace = std::format("It {:6} {:6} | T(s) {:.2f}", nIter, nIterNoImprovement, params.activeSeconds());

		if (const Individual * best = getBestFeasible())
			trace += std::format(" | Feas {} {:.2f} {:.2f}", feasibleSubpop.size(), best->eval.penalizedCost, getAverageCost(feasibleSubpop));
		else trace += " | NO-FEASIBLE";

		if (const Individual * best = getBestInfeasible())
			trace += std::format(" | Inf {} {:.2f} {:.2f}", infeasibleSubpop.size(), best->eval.penalizedCost, getAverageCost(infeasibleSubpop));
		else trace += " | NO-INFEASIBLE";

		trace += std::format(" | Div {:.2f} {:.2f}", getDiversity(feasibleSubpop), getDiversity(infeasibleSubpop));
		trace += std::format(" | Feas {:.2f} {:.2f} {:.2f}", listFeasibilityLoad.fraction(), listFeasibilityGroups.fraction(), listFeasibilityLinks.fraction());
		trace += std::format(" | Pen {:.2f} {:.2f} {:.2f}", params.penalties.load, params.penalties.groups, params.penalties.link);
		trace += std::format(" | Best {:.2f} | Pool {}", getBestFound() != nullptr ? getBestFound()->eval.length : -1., feasiblePool.size());
		params.log() << trace << std::endl;
	}
}

double Population::brokenPairsDistance(const Individual & indiv1, const Individual & indiv2) const
{
	return indiv1.linkBits.normalizedDistance(indiv2.linkBits);
}

double Population::getDiversity(const SubPopulation & pop)
{
	double average = 0.;
	int size = std::min<int>(params.ap.mu, pop.size()); // Only monitoring the "mu" better solutions to avoid too much noise in the measurements
	const ProximityTable & proximity = proximityOf(pop);
	for (int i = 0; i < size; i++) average += proximity.averageClosest(pop[i]->proximitySlot, size);
	if (size > 0) return average / (double)size;
	else return -1.0;
}

double Population::getAverageCost(const SubPopulation & pop) const
{
	double average = 0.;
	int size = std::min<int>(params.ap.mu, pop.size()); // Only monitoring the "mu" better solutions to avoid too much noise in the measurements
	for (int i = 0; i < size; i++) average += pop[i]->eval.penalizedCost;
	if (size > 0) return average / (double)size;
	else return -1.0;
}

Population::Population(Params & params, LocalSearch & localSearch)
	: params(params), localSearch(localSearch),
	  feasibleDiversity(params.ap.nClose), infeasibleDiversity(params.ap.nClose),
	  listFeasibilityLoad(params.ap.nIterPenaltyManagement),
	  listFeasibilityGroups(params.ap.nIterPenaltyManagement),
	  listFeasibilityLinks(params.ap.nIterPenaltyManagement),
	  bestSolutionRestart(params), bestSolutionOverall(params), muGiven(params.ap.mu),
	  tuning(params.ap.autotune ? "pending" : "off")
{
}

Population::~Population()
{
	for (Individual * indiv : feasibleSubpop) delete indiv;
	for (Individual * indiv : infeasibleSubpop) delete indiv;
	for (Individual * indiv : freeIndividuals) delete indiv;
}
