#include "Population.h"
#include <functional>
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
		params.logStream << "----- BUILDING INITIAL POPULATION";
		if (nbGiven > 0) params.logStream << ", STARTING FROM " << nbGiven << " GIVEN SOLUTIONS";
		params.logStream << std::endl;
	}

	for (int i = nbGiven; i < 4*params.ap.mu ; i++)
	{
		// One individual is always generated when there is nothing to select from yet, even if the
		// time limit is already spent, so that the genetic algorithm never starts on an empty population
		const bool isPopulationEmpty = feasibleSubpop.empty() && infeasibleSubpop.empty();
		if (!isPopulationEmpty && params.ap.timeLimit != 0 && params.elapsedSeconds() >= params.ap.timeLimit) break;
		Individual randomIndiv(params);
		split.generalSplit(randomIndiv, params.nbVehicles);
		localSearch.run(randomIndiv, params.penaltyCapacity, params.penaltyDuration);
		addIndividual(randomIndiv, true);
		if (!randomIndiv.eval.isFeasible && params.ran() % 2 == 0)  // Repair half of the solutions in case of infeasibility
		{
			localSearch.run(randomIndiv, params.penaltyCapacity*10., params.penaltyDuration*10.);
			if (randomIndiv.eval.isFeasible) addIndividual(randomIndiv, false);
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
		listFeasibilityLoad.push_back(indiv.eval.capacityExcess < MY_EPSILON);
		listFeasibilityDuration.push_back(indiv.eval.durationExcess < MY_EPSILON);
		listFeasibilityLoad.pop_front();
		listFeasibilityDuration.pop_front();
	}

	// Find the adequate subpopulation in relation to the individual feasibility
	SubPopulation & subpop = (indiv.eval.isFeasible) ? feasibleSubpop : infeasibleSubpop;

	// Create a copy of the individual and updade the proximity structures calculating inter-individual distances
	Individual * myIndividual = new Individual(indiv);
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
		if (myDistance < MY_EPSILON) hasClone = true;
		insertByProximity(myIndividual2->indivsPerProximity, { myDistance, myIndividual });
		insertByProximity(myIndividual->indivsPerProximity, { myDistance, myIndividual2 });
	}
	if (hasClone) nbClonesInserted++;

	// Identify the correct location in the subpopulation and insert the individual
	int place = (int)subpop.size();
	while (place > 0 && subpop[place - 1]->eval.penalizedCost > indiv.eval.penalizedCost - MY_EPSILON) place--;
	subpop.emplace(subpop.begin() + place, myIndividual);

	// Trigger a survivor selection if the maximimum subpopulation size is exceeded
	if ((int)subpop.size() > params.ap.mu + params.ap.lambda)
		while ((int)subpop.size() > params.ap.mu)
			removeWorstBiasedFitness(subpop);

	offerToPool(indiv);

	// Track best solution
	if (indiv.eval.isFeasible && indiv.eval.penalizedCost < bestSolutionRestart.eval.penalizedCost - MY_EPSILON)
	{
		bestSolutionRestart = indiv; // Copy
		if (indiv.eval.penalizedCost < bestSolutionOverall.eval.penalizedCost - MY_EPSILON)
		{
			bestSolutionOverall = indiv;
		}
		return true;
	}
	else
		return false;
}

void Population::updateBiasedFitnesses(SubPopulation & pop)
{
	// Ranking the individuals based on their diversity contribution (decreasing order of distance)
	std::vector <std::pair <double, int> > ranking;
	for (int i = 0 ; i < (int)pop.size(); i++) 
		ranking.push_back({-averageBrokenPairsDistanceClosest(*pop[i],params.ap.nbClose),i});
	std::sort(ranking.begin(), ranking.end());

	// Updating the biased fitness values
	if (pop.size() == 1) 
		pop[0]->biasedFitness = 0;
	else
	{
		for (int i = 0; i < (int)pop.size(); i++)
		{
			double divRank = (double)i / (double)(pop.size() - 1); // Ranking from 0 to 1
			double fitRank = (double)ranking[i].second / (double)(pop.size() - 1);
			if ((int)pop.size() <= params.ap.nbElite) // Elite individuals cannot be smaller than population size
				pop[ranking[i].second]->biasedFitness = fitRank;
			else 
				pop[ranking[i].second]->biasedFitness = fitRank + (1.0 - (double)params.ap.nbElite / (double)pop.size()) * divRank;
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
	double worstIndividualBiasedFitness = -1.e30;
	for (int i = 1; i < (int)pop.size(); i++)
	{
		bool isClone = (averageBrokenPairsDistanceClosest(*pop[i],1) < MY_EPSILON); // A distance equal to 0 indicates that a clone exists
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
	if (params.verbose) params.logStream << "----- RESET: CREATING A NEW POPULATION -----" << std::endl;
	for (Individual * indiv : feasibleSubpop) release(indiv);
	for (Individual * indiv : infeasibleSubpop) release(indiv);
	feasibleSubpop.clear();
	infeasibleSubpop.clear();
	bestSolutionRestart = Individual(params);
}

void Population::managePenalties()
{
	// Setting some bounds [0.1,100000] to the penalty values for safety
	double fractionFeasibleLoad = (double)std::count(listFeasibilityLoad.begin(), listFeasibilityLoad.end(), true) / (double)listFeasibilityLoad.size();
	if (fractionFeasibleLoad < params.ap.targetFeasible - 0.05 && params.penaltyCapacity < 100000.)
		params.penaltyCapacity = std::min<double>(params.penaltyCapacity * params.ap.penaltyIncrease, 100000.);
	else if (fractionFeasibleLoad > params.ap.targetFeasible + 0.05 && params.penaltyCapacity > 0.1)
		params.penaltyCapacity = std::max<double>(params.penaltyCapacity * params.ap.penaltyDecrease, 0.1);

	// Setting some bounds [0.1,100000] to the penalty values for safety
	double fractionFeasibleDuration = (double)std::count(listFeasibilityDuration.begin(), listFeasibilityDuration.end(), true) / (double)listFeasibilityDuration.size();
	if (fractionFeasibleDuration < params.ap.targetFeasible - 0.05 && params.penaltyDuration < 100000.)
		params.penaltyDuration = std::min<double>(params.penaltyDuration * params.ap.penaltyIncrease, 100000.);
	else if (fractionFeasibleDuration > params.ap.targetFeasible + 0.05 && params.penaltyDuration > 0.1)
		params.penaltyDuration = std::max<double>(params.penaltyDuration * params.ap.penaltyDecrease, 0.1);

	// Update the evaluations
	for (int i = 0; i < (int)infeasibleSubpop.size(); i++)
		infeasibleSubpop[i]->eval.penalizedCost = infeasibleSubpop[i]->eval.distance
		+ params.penaltyCapacity * infeasibleSubpop[i]->eval.capacityExcess
		+ params.penaltyDuration * infeasibleSubpop[i]->eval.durationExcess;

	// If needed, reorder the individuals in the infeasible subpopulation since the penalty values have changed (simple bubble sort for the sake of simplicity)
	for (int i = 0; i < (int)infeasibleSubpop.size(); i++)
	{
		for (int j = 0; j < (int)infeasibleSubpop.size() - i - 1; j++)
		{
			if (infeasibleSubpop[j]->eval.penalizedCost > infeasibleSubpop[j + 1]->eval.penalizedCost + MY_EPSILON)
			{
				Individual * indiv = infeasibleSubpop[j];
				infeasibleSubpop[j] = infeasibleSubpop[j + 1];
				infeasibleSubpop[j + 1] = indiv;
			}
		}
	}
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
	updateBiasedFitnesses(feasibleSubpop);
	updateBiasedFitnesses(infeasibleSubpop);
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

const Individual * Population::getBestFound()
{
	if (bestSolutionOverall.eval.penalizedCost < 1.e29) return &bestSolutionOverall;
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

std::vector < const Individual * > Population::getFeasiblePool() const
{
	return std::vector < const Individual * >(feasiblePool.begin(), feasiblePool.end());
}

void Population::offerToPool(const Individual & indiv)
{
	if (!indiv.eval.isFeasible) return;
	const double cost = indiv.eval.penalizedCost;
	const int poolSize = params.ap.mu + params.ap.lambda;
	if ((int)feasiblePool.size() >= poolSize && cost > feasiblePool.back()->eval.penalizedCost - MY_EPSILON) return;

	// A copy of a member has the same cost up to rounding, so only the members of nearly equal cost are compared
	auto byCost = [](const Individual * member, double value) { return member->eval.penalizedCost < value; };
	for (auto it = std::lower_bound(feasiblePool.begin(), feasiblePool.end(), cost - MY_EPSILON, byCost);
		it != feasiblePool.end() && (*it)->eval.penalizedCost < cost + MY_EPSILON; ++it)
		if (brokenPairsDistance(indiv, **it) < MY_EPSILON) return;

	// Inserted after the members of equal cost, so that the earlier one comes first
	Individual * copy = new Individual(indiv);
	copy->indivsPerProximity.clear();
	auto place = std::upper_bound(feasiblePool.begin(), feasiblePool.end(), cost,
		[](double value, const Individual * member) { return value < member->eval.penalizedCost; });
	feasiblePool.insert(place, copy);
	if ((int)feasiblePool.size() > poolSize)
	{
		delete feasiblePool.back();
		feasiblePool.pop_back();
	}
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
		trace << " | Feas " << (double)std::count(listFeasibilityLoad.begin(), listFeasibilityLoad.end(), true) / (double)listFeasibilityLoad.size() << " " << (double)std::count(listFeasibilityDuration.begin(), listFeasibilityDuration.end(), true) / (double)listFeasibilityDuration.size();
		trace << " | Pen " << params.penaltyCapacity << " " << params.penaltyDuration;
		params.logStream << trace.str() << std::endl;
	}
}

double Population::brokenPairsDistance(const Individual & indiv1, const Individual & indiv2) const
{
	int differences = 0;
	for (int j = 1; j <= params.nbClients; j++)
	{
		if (indiv1.successors[j] != indiv2.successors[j] && indiv1.successors[j] != indiv2.predecessors[j]) differences++;
		if (indiv1.predecessors[j] == 0 && indiv2.predecessors[j] != 0 && indiv2.successors[j] != 0) differences++;
	}
	return (double)differences / (double)params.nbClients;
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

Population::Population(Params & params, Split & split, LocalSearch & localSearch) : params(params), split(split), localSearch(localSearch), bestSolutionRestart(params), bestSolutionOverall(params)
{
	listFeasibilityLoad = std::list<bool>(params.ap.nbIterPenaltyManagement, true);
	listFeasibilityDuration = std::list<bool>(params.ap.nbIterPenaltyManagement, true);
}

Population::~Population()
{
	for (int i = 0; i < (int)feasibleSubpop.size(); i++) delete feasibleSubpop[i];
	for (int i = 0; i < (int)infeasibleSubpop.size(); i++) delete infeasibleSubpop[i];
	for (Individual * indiv : feasiblePool) delete indiv;
}
