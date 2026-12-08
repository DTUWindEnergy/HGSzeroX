#include "Population.h"
#include <functional>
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

	for (int i = nbGiven; i < 4*params.ap.mu ; i++)
	{
		// One individual is always generated when there is nothing to select from yet, even if the
		// time limit is already spent, so that the genetic algorithm never starts on an empty population
		const bool isPopulationEmpty = feasibleSubpop.empty() && infeasibleSubpop.empty();
		if (!isPopulationEmpty && params.ap.timeLimit != 0 && params.elapsedSeconds() >= params.ap.timeLimit) break;

		Individual randomIndiv(params);
		split.generalSplit(randomIndiv, params.maxGroups, params.ran, false);
		localSearch.run(randomIndiv, params.penalties);
		addIndividual(randomIndiv, true);
		repairCrossings(randomIndiv);
		if (!randomIndiv.eval.isSearchFeasible && params.ran() % 2 == 0)  // Repair half of the solutions in case of infeasibility
		{
			localSearch.run(randomIndiv, params.penalties.scaled(10.));
			if (randomIndiv.eval.isSearchFeasible)
			{
				addIndividual(randomIndiv, false);
				repairCrossings(randomIndiv);
			}
		}
	}
}

bool Population::addIndividual(const Individual & indiv, bool updateFeasible)
{
	return addIndividual(indiv, updateFeasible, NULL);
}

bool Population::addIndividual(const Individual & indiv, bool updateFeasible, const std::vector < std::pair < const Individual *, double > > & knownDistances)
{
	return addIndividual(indiv, updateFeasible, &knownDistances);
}

bool Population::addIndividual(const Individual & indiv, bool updateFeasible, const std::vector < std::pair < const Individual *, double > > * knownDistances)
{
	if (updateFeasible)
	{
		listFeasibilityLoad.push(indiv.eval.loadViolation == 0. && indiv.eval.rootLoadViolation == 0.);
		listFeasibilityGroups.push(indiv.eval.groupsShortfall == 0 && indiv.eval.rootFeedersViolation == 0);
		listFeasibilityLinks.push(indiv.eval.nbUnavailable == 0);
	}

	// Find the adequate subpopulation in relation to the individual feasibility
	SubPopulation & subpop = (indiv.eval.isSearchFeasible) ? feasibleSubpop : infeasibleSubpop;

	// Create a copy of the individual and update the proximity structures calculating inter-individual distances
	Individual * myIndividual = new Individual(indiv);
	if (!indiv.eval.isSearchFeasible) myIndividual->discoveryTime = params.elapsedSeconds();
	bool hasClone = false;
	for (Individual * myIndividual2 : subpop)
	{
		double myDistance = -1.;
		if (knownDistances != NULL)
		{
			auto known = std::lower_bound(knownDistances->begin(), knownDistances->end(), (const Individual *)myIndividual2,
				[](const std::pair < const Individual *, double > & entry, const Individual * key) { return std::less < const Individual * >()(entry.first, key); });
			if (known != knownDistances->end() && known->first == myIndividual2) myDistance = known->second;
		}
		if (myDistance < 0.) myDistance = brokenPairsDistance(*myIndividual,*myIndividual2);
		if (myDistance < 1.e-9) hasClone = true;
		insertByProximity(myIndividual2->indivsPerProximity, { myDistance, myIndividual });
		insertByProximity(myIndividual->indivsPerProximity, { myDistance, myIndividual2 });
	}
	if (hasClone) nbClonesInserted++;

	// Identify the correct location in the subpopulation and insert the individual
	const double eps = params.d().lengthEps;
	int place = (int)subpop.size();
	while (place > 0 && subpop[place - 1]->eval.penalizedCost > indiv.eval.penalizedCost - eps) place--;
	subpop.emplace(subpop.begin() + place, myIndividual);

	// Trigger a survivor selection if the maximum subpopulation size is exceeded
	if ((int)subpop.size() > params.ap.mu + params.ap.lambda)
		while ((int)subpop.size() > params.ap.mu)
			removeWorstBiasedFitness(subpop);
	if (indiv.eval.isSearchFeasible) feasibleFitnessStale = true;
	else infeasibleFitnessStale = true;

	if (indiv.eval.isFeasible) offerOutput(indiv);
	else if (indiv.eval.isSearchFeasible && !bestSolutionOverall.eval.isFeasible &&
		(!crossingFallback || std::tie(indiv.eval.nbCrossings, indiv.eval.length) <
		std::tie(crossingFallback->eval.nbCrossings, crossingFallback->eval.length)))
	{
		crossingFallback = std::make_unique<Individual>(indiv);
		crossingFallback->discoveryTime = params.elapsedSeconds();
	}

	// Track best solution of the search
	if (indiv.eval.isSearchFeasible && indiv.eval.penalizedCost < bestSolutionRestart.eval.penalizedCost - eps)
	{
		bestSolutionRestart = indiv; // Copy
		return true;
	}
	else
		return false;
}

void Population::offerOutput(const Individual & indiv)
{
	offerToPool(indiv);
	if (!bestSolutionOverall.eval.isFeasible || indiv.eval.length < bestSolutionOverall.eval.length - params.d().lengthEps)
	{
		bestSolutionOverall = indiv;
		bestSolutionOverall.discoveryTime = params.elapsedSeconds();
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
	if (repairedCrossingHashes &&
		std::binary_search(repairedCrossingHashes->begin(), repairedCrossingHashes->end(), indiv.linkBits.hash))
		return false;
	return true;
}

void Population::recordCrossingRepair(uint64_t linkHash)
{
	if (repairedCrossingHashes && std::binary_search(repairedCrossingHashes->begin(), repairedCrossingHashes->end(), linkHash))
		return;
	if (!repairedCrossingHashes)
	{
		repairedCrossingHashes = std::make_shared<std::vector<uint64_t>>(1, linkHash);
		return;
	}
	if (repairedCrossingHashes.use_count() == 1)
	{
		auto pos = std::lower_bound(repairedCrossingHashes->begin(), repairedCrossingHashes->end(), linkHash);
		repairedCrossingHashes->insert(pos, linkHash);
		return;
	}
	auto updated = std::make_shared<std::vector<uint64_t>>(*repairedCrossingHashes);
	auto pos = std::lower_bound(updated->begin(), updated->end(), linkHash);
	updated->insert(pos, linkHash);
	repairedCrossingHashes = std::move(updated);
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
		bool isClone = (averageBrokenPairsDistanceClosest(*pop[i],1) < 1.e-9); // A distance equal to 0 indicates that a clone exists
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

	// Freeing memory
	release(worstIndividual);
}

void Population::release(Individual * indiv)
{
	if (retiredIndividuals != NULL) retiredIndividuals->push_back(indiv);
	else delete indiv;
}

void Population::restart()
{
	reset();
	generatePopulation();
}

void Population::reset()
{
	if (params.verbose) params.log() << "----- RESET: CREATING A NEW POPULATION -----" << std::endl;
	for (Individual * indiv : feasibleSubpop) release(indiv);
	for (Individual * indiv : infeasibleSubpop) release(indiv);
	feasibleSubpop.clear();
	infeasibleSubpop.clear();
	feasibleFitnessStale = true;
	infeasibleFitnessStale = true;
	repairedCrossingHashes.reset();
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
	return getBinaryTournament(params.ran);
}

const Individual & Population::getBinaryTournament (std::minstd_rand & rng)
{
	// Picking two individuals with uniform distribution over the union of the feasible and infeasible subpopulations
	std::uniform_int_distribution<> distr(0, feasibleSubpop.size() + infeasibleSubpop.size() - 1);
	int place1 = distr(rng);
	int place2 = distr(rng);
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

std::vector < const Individual * > Population::getFeasibleSubpop() const
{
	return std::vector < const Individual * >(feasibleSubpop.begin(), feasibleSubpop.end());
}

std::vector < const Individual * > Population::getInfeasibleSubpop() const
{
	return std::vector < const Individual * >(infeasibleSubpop.begin(), infeasibleSubpop.end());
}

const std::vector < PoolRecord > & Population::getFeasiblePool() const
{
	return feasiblePool;
}

void Population::offerToPool(const Individual & indiv)
{
	if (!indiv.eval.isFeasible) return;
	const double length = indiv.eval.length;
	const double blockage = indiv.eval.blockage;
	if ((int)feasiblePool.size() >= params.ap.poolSize && length > feasiblePool.back().length) return;
	const double eps = params.d().lengthEps;
	auto dominates = [eps](double lenA, double blkA, double lenB, double blkB) { return lenA <= lenB + eps && blkA <= blkB; };

	// Members are shorter first, so only those up to the length of indiv may dominate it
	int nbDominating = 0;
	for (const PoolRecord & member : feasiblePool)
	{
		if (member.length > length + eps) break;
		if (!dominates(member.length, member.blockage, length, blockage)) continue;
		if (member.length > length - eps && member.blockage == blockage && member.linkBits == indiv.linkBits)
			return;
		if (++nbDominating >= params.ap.poolDepth) return;
	}

	PoolRecord record;
	record.linkBits = indiv.linkBits;
	record.length = length;
	record.blockage = blockage;

	// Inserted after the members of equal length, so that the earlier one comes first
	auto place = std::upper_bound(feasiblePool.begin(), feasiblePool.end(), length,
		[](double value, const PoolRecord & member) { return value < member.length; });
	feasiblePool.insert(place, std::move(record));

	// Evict the members that poolDepth others now dominate (the earlier of two equal ones counts as dominating the later one)
	std::vector < char > isEvicted(feasiblePool.size(), 0);
	for (size_t i = 0; i < feasiblePool.size(); i++)
	{
		int count = 0;
		for (size_t j = 0; j < feasiblePool.size() && count < params.ap.poolDepth; j++)
		{
			if (i == j || !dominates(feasiblePool[j].length, feasiblePool[j].blockage, feasiblePool[i].length, feasiblePool[i].blockage)) continue;
			if (dominates(feasiblePool[i].length, feasiblePool[i].blockage, feasiblePool[j].length, feasiblePool[j].blockage) && j > i) continue;
			count++;
		}
		isEvicted[i] = (count >= params.ap.poolDepth);
	}
	size_t write = 0;
	for (size_t i = 0; i < feasiblePool.size(); i++)
	{
		if (!isEvicted[i])
		{
			if (write != i) feasiblePool[write] = std::move(feasiblePool[i]);
			write++;
		}
	}
	feasiblePool.resize(write);
	if ((int)feasiblePool.size() > params.ap.poolSize)
		feasiblePool.resize(params.ap.poolSize);
}

void Population::printState(int nbIter, int nbIterNoImprovement)
{
	if (params.verbose)
	{
		std::ostringstream trace;
		trace << "It " << std::setw(6) << nbIter
			<< " " << std::setw(6) << nbIterNoImprovement
			<< " | T(s) " << std::fixed << std::setprecision(2)
			<< params.elapsedSeconds();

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
}

Population::~Population()
{
	for (int i = 0; i < (int)feasibleSubpop.size(); i++) delete feasibleSubpop[i];
	for (int i = 0; i < (int)infeasibleSubpop.size(); i++) delete infeasibleSubpop[i];
}
