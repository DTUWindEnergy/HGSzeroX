#include "Population.h"
#include <tuple>
#include <iomanip>
#include <sstream>
#include <stdexcept>

// Inserts after the equal elements, as std::multiset::insert does
static void insertByProximity(std::vector < std::pair < double, Individual * > > & proximity, const std::pair < double, Individual * > & entry)
{
	proximity.insert(std::upper_bound(proximity.begin(), proximity.end(), entry), entry);
}

void Population::generatePopulation()
{
	// Individuals given before the run count towards the initial population, so that supplying
	// starting solutions displaces random ones instead of being generated on top of them
	const int nbGiven = (int)(feasibleSubpop.size() + infeasibleSubpop.size());
	if (params.verbose)
	{
		params.log() << "----- BUILDING INITIAL POPULATION";
		if (nbGiven > 0) params.log() << ", STARTING FROM " << nbGiven << " GIVEN SOLUTIONS";
		params.log() << std::endl;
	}

	// Autotune decides after the probe, unless the budget is a number of iterations only
	if (initialSize < 0 && (!params.ap.autotune || params.ap.timeLimit <= 0.)) decideTuning(0., nbGiven, 0.);
	const double probeStart = params.activeSeconds();
	int nbBuilt = 0;

	for (int i = nbGiven; ; i++)
	{
		if (initialSize < 0 && i >= probeSize())
			decideTuning(nbBuilt > 0 ? (params.activeSeconds() - probeStart) / nbBuilt : 0., i, params.ap.timeLimit - params.activeSeconds());
		if (initialSize >= 0 && i >= initialSize && !needsMoreInitial(i)) break;

		// One individual is always generated when there is nothing to select from yet, even if the
		// time limit is already spent, so that the genetic algorithm never starts on an empty population
		const bool isPopulationEmpty = feasibleSubpop.empty() && infeasibleSubpop.empty();
		if (!isPopulationEmpty && params.isTimeUp()) break;
		nbBuilt++;

		Individual randomIndiv(params);
		split.generalSplit(randomIndiv, params.maxGroups, params.ran, false);
		educateAndAdd(randomIndiv);
	}

	// A budget spent before the probe ends leaves no time for the genetic algorithm: the smallest level
	if (initialSize < 0) decideTuning(0., 0, 0.);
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

bool Population::educateAndAdd(Individual & indiv)
{
	localSearch.run(indiv, params.penalties);
	bool isNewBest = addIndividual(indiv, true);
	isNewBest = repairCrossings(indiv) || isNewBest;
	if (!indiv.eval.isSearchFeasible && params.ran() % 2 == 0) // Repair half of the solutions in case of infeasibility
	{
		if (localSearch.repairInfeasible(indiv, params.infeasibleRepairPenalties(params.penalties)))
		{
			isNewBest = addIndividual(indiv, false) || isNewBest;
			isNewBest = repairCrossings(indiv) || isNewBest;
		}
	}
	return isNewBest;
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
		listFeasibilityLinks.push(myIndividual->eval.nbUnavailable == 0);
	}

	// Find the adequate subpopulation in relation to the individual feasibility
	const bool isSearchFeasible = myIndividual->eval.isSearchFeasible;
	SubPopulation & subpop = isSearchFeasible ? feasibleSubpop : infeasibleSubpop;

	if (!isSearchFeasible) stampDiscovery(*myIndividual);
	myIndividual->indivsPerProximity.clear();
	myIndividual->indivsPerProximity.reserve(size_t(params.ap.mu + params.ap.lambda));
	for (Individual * myIndividual2 : subpop)
	{
		const double myDistance = brokenPairsDistance(*myIndividual, *myIndividual2);
		insertByProximity(myIndividual2->indivsPerProximity, { myDistance, myIndividual });
		myIndividual->indivsPerProximity.emplace_back(myDistance, myIndividual2);
	}
	std::sort(myIndividual->indivsPerProximity.begin(), myIndividual->indivsPerProximity.end());

	// Identify the correct location in the subpopulation and insert the individual
	const double eps = params.d().lengthEps;
	int place = (int)subpop.size();
	while (place > 0 && subpop[place - 1]->eval.penalizedCost > myIndividual->eval.penalizedCost - eps) place--;
	subpop.emplace(subpop.begin() + place, myIndividual);

	// Record outputs and best-of-restart before survivor selection may evict and delete myIndividual
	if (myIndividual->eval.isFeasible) offerOutput(*myIndividual);
	else if (isSearchFeasible && !bestSolutionOverall.eval.isFeasible &&
		(!crossingFallback || std::tie(myIndividual->eval.nbCrossings, myIndividual->eval.length) <
		std::tie(crossingFallback->eval.nbCrossings, crossingFallback->eval.length)))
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

	// Trigger a survivor selection if the maximum subpopulation size is exceeded
	if ((int)subpop.size() > params.ap.mu + params.ap.lambda)
		while ((int)subpop.size() > params.ap.mu)
			removeWorstBiasedFitness(subpop);
	if (isSearchFeasible) feasibleFitnessStale = true;
	else infeasibleFitnessStale = true;

	return isNewBest;
}

void Population::stampDiscovery(Individual & indiv) const
{
	indiv.discoveryTime = params.activeSeconds();
	indiv.discoveryIter = iterInRestart;
	indiv.discoveryRestart = nbRestarts;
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
	if (!indiv.eval.isSearchFeasible || indiv.eval.nbCrossings <= 0 || indiv.eval.length >= outputThreshold())
		return false;
	return !std::binary_search(repairedCrossingHashes.begin(), repairedCrossingHashes.end(), indiv.linkBits.hash);
}

void Population::recordCrossingRepair(uint64_t linkHash)
{
	auto pos = std::lower_bound(repairedCrossingHashes.begin(), repairedCrossingHashes.end(), linkHash);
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

void Population::updateBiasedFitnesses(SubPopulation & pop)
{
	// Ranking the individuals based on their diversity contribution (decreasing order of distance)
	rankingBuffer.clear();
	rankingBuffer.reserve(pop.size());
	for (int i = 0 ; i < (int)pop.size(); i++)
		rankingBuffer.emplace_back(-averageBrokenPairsDistanceClosest(*pop[i], params.ap.nbClose), i);
	std::sort(rankingBuffer.begin(), rankingBuffer.end());

	// Updating the biased fitness values
	if (pop.size() == 1)
		pop[0]->biasedFitness = 0;
	else
	{
		for (int i = 0; i < (int)pop.size(); i++)
		{
			double divRank = (double)i / (double)(pop.size() - 1); // Ranking from 0 to 1
			double fitRank = (double)rankingBuffer[i].second / (double)(pop.size() - 1);
			if ((int)pop.size() <= params.ap.nbElite) // Elite individuals cannot be smaller than population size
				pop[rankingBuffer[i].second]->biasedFitness = fitRank;
			else
				pop[rankingBuffer[i].second]->biasedFitness = fitRank + (1.0 - (double)params.ap.nbElite / (double)pop.size()) * divRank;
		}
	}
}

void Population::removeWorstBiasedFitness(SubPopulation & pop)
{
	updateBiasedFitnesses(pop);
	if (pop.size() <= 1) throw std::logic_error("Eliminating the best individual: this should not occur in HGS");

	Individual * worstIndividual = NULL;
	int worstIndividualPosition = -1;
	bool isWorstIndividualClone = false;
	double worstIndividualBiasedFitness = -std::numeric_limits<double>::infinity();
	for (int i = 1; i < (int)pop.size(); i++)
	{
		bool isClone = (!pop[i]->indivsPerProximity.empty() && pop[i]->indivsPerProximity[0].first < 1.e-9); // A distance equal to 0 indicates that a clone exists
		if ((isClone && !isWorstIndividualClone) || (isClone == isWorstIndividualClone && pop[i]->biasedFitness > worstIndividualBiasedFitness))
		{
			worstIndividualBiasedFitness = pop[i]->biasedFitness;
			isWorstIndividualClone = isClone;
			worstIndividualPosition = i;
			worstIndividual = pop[i];
		}
	}

	// Removing the individual from the population and freeing memory
	pop.erase(pop.begin() + worstIndividualPosition); 

	// Cleaning its distances from the other individuals in the population. Distances are recorded
	// on both sides, so each entry of the removed individual locates the matching entry exactly.
	for (const std::pair < double, Individual * > & entry : worstIndividual->indivsPerProximity)
	{
		std::vector < std::pair < double, Individual * > > & proximity = entry.second->indivsPerProximity;
		auto it = std::lower_bound(proximity.begin(), proximity.end(), std::pair < double, Individual * >(entry.first, worstIndividual));
		if (it == proximity.end() || it->second != worstIndividual) throw std::logic_error("Asymmetric proximity structure: this should not occur in HGS");
		proximity.erase(it);
	}

	// Recycle the individual slot instead of freeing its internal vectors
	worstIndividual->indivsPerProximity.clear();
	freeIndividuals.push_back(worstIndividual);
}

void Population::restart()
{
	reset();
	generatePopulation();
}

void Population::reset()
{
	if (params.verbose) params.log() << "----- RESET: CREATING A NEW POPULATION -----" << std::endl;
	for (Individual * indiv : feasibleSubpop) { indiv->indivsPerProximity.clear(); freeIndividuals.push_back(indiv); }
	for (Individual * indiv : infeasibleSubpop) { indiv->indivsPerProximity.clear(); freeIndividuals.push_back(indiv); }
	feasibleSubpop.clear();
	infeasibleSubpop.clear();
	feasibleFitnessStale = true;
	infeasibleFitnessStale = true;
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
	std::stable_sort(infeasibleSubpop.begin(), infeasibleSubpop.end(),
		[](const Individual * a, const Individual * b) { return a->eval.penalizedCost < b->eval.penalizedCost; });
	infeasibleFitnessStale = true;
}

const Individual & Population::getBinaryTournament ()
{
	updateBiasedFitnesses();
	// Picking two individuals with uniform distribution over the union of the feasible and infeasible subpopulations
	std::uniform_int_distribution<> distr(0, feasibleSubpop.size() + infeasibleSubpop.size() - 1);
	int place1 = distr(params.ran);
	int place2 = distr(params.ran);
	Individual * indiv1 = (place1 >= (int)feasibleSubpop.size()) ? infeasibleSubpop[place1 - feasibleSubpop.size()] : feasibleSubpop[place1];
	Individual * indiv2 = (place2 >= (int)feasibleSubpop.size()) ? infeasibleSubpop[place2 - feasibleSubpop.size()] : feasibleSubpop[place2];

	// Keeping the best of the two in terms of biased fitness
	if (indiv1->biasedFitness < indiv2->biasedFitness) return *indiv1 ;
	else return *indiv2 ;
}

void Population::updateBiasedFitnesses()
{
	if (feasibleFitnessStale)
	{
		updateBiasedFitnesses(feasibleSubpop);
		feasibleFitnessStale = false;
	}
	if (infeasibleFitnessStale)
	{
		updateBiasedFitnesses(infeasibleSubpop);
		infeasibleFitnessStale = false;
	}
}

const Individual * Population::getBestFeasible ()
{
	if (!feasibleSubpop.empty()) return feasibleSubpop[0] ;
	else return NULL ;
}

const Individual * Population::getBestInfeasible ()
{
	if (!infeasibleSubpop.empty()) return infeasibleSubpop[0] ;
	else return NULL ;
}

Individual * Population::resultCandidate()
{
	if (bestSolutionOverall.eval.isFeasible) return &bestSolutionOverall;
	if (crossingFallback) return crossingFallback.get();
	if (!infeasibleSubpop.empty()) return infeasibleSubpop[0];
	return NULL;
}

const Individual * Population::getBestFound()
{
	if (bestSolutionOverall.eval.isFeasible) return &bestSolutionOverall;
	else return NULL;
}

const std::vector < PoolRecord > & Population::getFeasiblePool() const
{
	return feasiblePool;
}

void Population::offerToPool(const Individual & indiv)
{
	const double length = indiv.eval.length;
	if ((int)feasiblePool.size() >= params.ap.poolSize && length > feasiblePool.back().length) return;
	indiv.computeBlockage(params, blockageScratch, rootMaskScratch);
	const std::vector<int> & blockage = blockageScratch;
	const double eps = params.d().lengthEps;
	const int R = params.d().nbRoots;
	auto dominates = [eps, R](double lenA, const std::vector<int> & blkA, double lenB, const std::vector<int> & blkB) {
		if (lenA > lenB + eps) return false;
		for (int r = 0; r < R; r++)
			if (blkA[size_t(r)] > blkB[size_t(r)]) return false;
		return true;
	};

	// Members are shorter first, so only those up to the length of indiv may dominate it
	int nbDominating = 0;
	for (const PoolRecord & member : feasiblePool)
	{
		if (member.length > length + eps) break;
		if (!dominates(member.length, member.blockage, length, blockage)) continue;
		if (member.length > length - eps && member.blockage == blockage && member.linkBits == indiv.linkBits)
			return;
		if (++nbDominating > params.ap.poolMaxDominators) return;
	}

	PoolRecord record;
	record.linkBits = indiv.linkBits;
	record.length = length;
	record.blockage = blockage;

	// Inserted after the members of equal length, so that the earlier one comes first
	auto place = std::upper_bound(feasiblePool.begin(), feasiblePool.end(), length,
		[](double value, const PoolRecord & member) { return value < member.length; });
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

void Population::printState(int nbIter, int nbIterNoImprovement)
{
	if (params.verbose)
	{
		std::ostringstream trace;
		trace << "It " << std::setw(6) << nbIter
			<< " " << std::setw(6) << nbIterNoImprovement
			<< " | T(s) " << std::fixed << std::setprecision(2)
			<< params.activeSeconds();

		if (getBestFeasible() != NULL) trace << " | Feas " << feasibleSubpop.size() << " " << getBestFeasible()->eval.penalizedCost << " " << getAverageCost(feasibleSubpop);
		else trace << " | NO-FEASIBLE";

		if (getBestInfeasible() != NULL) trace << " | Inf " << infeasibleSubpop.size() << " " << getBestInfeasible()->eval.penalizedCost << " " << getAverageCost(infeasibleSubpop);
		else trace << " | NO-INFEASIBLE";

		trace << " | Div " << getDiversity(feasibleSubpop) << " " << getDiversity(infeasibleSubpop);
		trace << " | Feas " << listFeasibilityLoad.fraction() << " " << listFeasibilityGroups.fraction() << " " << listFeasibilityLinks.fraction();
		trace << " | Pen " << params.penalties.load << " " << params.penalties.groups << " " << params.penalties.link;
		trace << " | Best " << (getBestFound() != NULL ? getBestFound()->eval.length : -1.) << " | Pool " << feasiblePool.size();
		params.log() << trace.str() << std::endl;
	}
}

double Population::brokenPairsDistance(const Individual & indiv1, const Individual & indiv2) const
{
	if (!indiv1.linkBits.empty() && !indiv2.linkBits.empty())
		return indiv1.linkBits.normalizedDistance(indiv2.linkBits);
	int differences = 0;
	for (int j = 1; j <= params.nbTerminals; j++)
	{
		if (indiv1.successors[j] != indiv2.successors[j] && indiv1.successors[j] != indiv2.predecessors[j]) differences++;
		if (indiv1.predecessors[j] == 0 && indiv2.predecessors[j] != 0 && indiv2.successors[j] != 0) differences++;
	}
	return (double)differences / (double)params.nbTerminals;
}

double Population::averageBrokenPairsDistanceClosest(const Individual & indiv, int nbClosest)
{
	double result = 0.;
	int maxSize = std::min<int>(nbClosest, indiv.indivsPerProximity.size());
	auto it = indiv.indivsPerProximity.begin();
	for (int i = 0; i < maxSize; i++)
	{
		result += it->first;
		++it;
	}
	return result / (double)maxSize;
}

double Population::getDiversity(const SubPopulation & pop)
{
	double average = 0.;
	int size = std::min<int>(params.ap.mu, pop.size()); // Only monitoring the "mu" better solutions to avoid too much noise in the measurements
	for (int i = 0; i < size; i++) average += averageBrokenPairsDistanceClosest(*pop[i],size);
	if (size > 0) return average / (double)size;
	else return -1.0;
}

double Population::getAverageCost(const SubPopulation & pop)
{
	double average = 0.;
	int size = std::min<int>(params.ap.mu, pop.size()); // Only monitoring the "mu" better solutions to avoid too much noise in the measurements
	for (int i = 0; i < size; i++) average += pop[i]->eval.penalizedCost;
	if (size > 0) return average / (double)size;
	else return -1.0;
}

Population::Population(Params & params, Split & split, LocalSearch & localSearch)
	: params(params), split(split), localSearch(localSearch),
	  listFeasibilityLoad(params.ap.nbIterPenaltyManagement),
	  listFeasibilityGroups(params.ap.nbIterPenaltyManagement),
	  listFeasibilityLinks(params.ap.nbIterPenaltyManagement),
	  bestSolutionRestart(params), bestSolutionOverall(params)
{
	muGiven = params.ap.mu;
	tuning = params.ap.autotune ? "pending" : "off";
}

Population::~Population()
{
	for (int i = 0; i < (int)feasibleSubpop.size(); i++) delete feasibleSubpop[i];
	for (int i = 0; i < (int)infeasibleSubpop.size(); i++) delete infeasibleSubpop[i];
	for (Individual * indiv : freeIndividuals) delete indiv;
}
