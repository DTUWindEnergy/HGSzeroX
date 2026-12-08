#include "LocalSearch.h"
#include <iterator>
#include <stdexcept>

void LocalSearch::run(Individual & indiv, const Penalties & penalties)
{
	this->penalties = penalties;
	updateMoveEps();
	hasCrossings = params.d().hasCrossings && penalties.crossing > 0.;
	nbRuns++;
	CostMatrix * matrix = NULL;
	for (CostMatrix & candidate : costMatrices)
		if (candidate.linkPenalty == penalties.link) matrix = &candidate;
	if (matrix == NULL)
	{
		matrix = &*std::min_element(costMatrices.begin(), costMatrices.end(), [](const CostMatrix & a, const CostMatrix & b) { return a.lastUse < b.lastUse; });
		matrix->cost.resize(stride * stride);
		matrix->feeder.resize(size_t(stride) * size_t(nbRoots));
		matrix->bestFeeder.resize(stride);
		for (int k = 0; k < stride * stride; k++) matrix->cost[k] = data->pairLength[k] + (data->pairLink[k] == -1 ? penalties.link : 0.);
		for (size_t k = 0; k < size_t(stride) * size_t(nbRoots); k++)
			matrix->feeder[k] = data->feederLength[k] + (data->isFeederAvailable[k] ? 0. : penalties.link);
		for (int i = 0; i < stride; i++)
			matrix->bestFeeder[i] = data->bestFeederLength[i] + (data->hasAvailableFeeder[i] ? 0. : penalties.link);
		matrix->linkPenalty = penalties.link;
	}
	matrix->lastUse = nbRuns;
	costMatrix = matrix->cost.data();
	feederPenalized = matrix->feeder.data();
	bestFeederPenalized = matrix->bestFeeder.data();
	// Move pricing relaxes the weighted arm split. Keep a feasible split if a move loses it.
	std::unique_ptr<Individual> before;
	if (data->armCapacity && indiv.eval.isFeasible) before = std::make_unique<Individual>(indiv);
	loadIndividual(indiv);

	// Shuffling the order of the nodes explored by the LS to allow for more diversity in the search, and
	// that of the neighbors of one terminal in 20 on average, so that these shuffles take linear time overall
	std::shuffle(orderNodes.begin(), orderNodes.end(), params.ran);
	for (int i = 1; i <= params.nbTerminals; i++)
		if (params.ran() % 20 == 0)
			std::shuffle(params.correlatedVertices[i].begin(), params.correlatedVertices[i].end(), params.ran);

	if (hasCrossings)
	{
		// Try the ends of currently crossing links first during repair.
		std::stable_partition(orderNodes.begin(), orderNodes.end(), [&](int i) {
			const Node & node = terminals[i];
			for (int neighbor : {node.prev->cour, node.next->cour})
			{
				int e = linkOf(i, neighbor);
				if (e >= 0 && crossCount[e]) return true;
			}
			return false;
		});
	}

	searchCompleted = false;
	for (loopID = 0; !searchCompleted; loopID++)
	{
		if (loopID > 1) // Allows at least two loops since some moves involving empty routes are not checked at the first loop
			searchCompleted = true;

		/* CLASSICAL ROUTE IMPROVEMENT (RI) MOVES SUBJECT TO A PROXIMITY RESTRICTION */
		for (int posU = 0; posU < params.nbTerminals; posU++)
		{
			nodeU = &terminals[orderNodes[posU]];
			int lastTestRINodeU = nodeU->whenLastTestedRI;
			nodeU->whenLastTestedRI = nbMoves;
			for (int posV = 0; posV < (int)params.correlatedVertices[nodeU->cour].size(); posV++)
			{
				nodeV = &terminals[params.correlatedVertices[nodeU->cour][posV]];
				if (hasCrossings || loopID == 0 || std::max<int>(nodeU->route->whenLastModified, nodeV->route->whenLastModified) > lastTestRINodeU) // only evaluate moves involving routes that have been modified since last move evaluations for nodeU
				{
					// Randomizing the order of the neighborhoods within this loop does not matter much as we are already randomizing the order of the node pairs (and it's not very common to find improving moves of different types for the same node pair)
					setLocalVariablesRouteU();
					setLocalVariablesRouteV();
					if (move1()) continue; // RELOCATE
					if (move2()) continue; // RELOCATE
					if (move3()) continue; // RELOCATE
					if (nodeUIndex <= nodeVIndex && move4()) continue; // SWAP
					if (move5()) continue; // SWAP
					if (nodeUIndex <= nodeVIndex && move6()) continue; // SWAP
					if (intraRouteMove && move7()) continue; // 2-OPT
					if (!intraRouteMove && nodeUIndex <= nodeVIndex && move8()) continue; // 2-OPT*
					if (!intraRouteMove && nodeUIndex <= nodeVIndex && move9()) continue; // 2-OPT*

					// Trying moves that insert nodeU directly after the root
					if (nodeV->prev->isRoot)
					{
						nodeV = nodeV->prev;
						setLocalVariablesRouteV();
						if (move1()) continue; // RELOCATE
						if (move2()) continue; // RELOCATE
						if (move3()) continue; // RELOCATE
						if (!intraRouteMove && move8()) continue; // 2-OPT*
						if (!intraRouteMove && move9()) continue; // 2-OPT*
					}
				}
			}

			/* MOVES INVOLVING AN EMPTY ROUTE -- NOT TESTED IN THE FIRST LOOP TO AVOID INCREASING TOO MUCH THE NUMBER OF GROUPS */
			if (loopID > 0)
			{
				const int emptyIdx = findFirstEmptyRoute();
				if (emptyIdx >= 0)
				{
					nodeV = routes[emptyIdx].root;
					setLocalVariablesRouteU();
					setLocalVariablesRouteV();
					if (hasRootBounds)
					{
						bool applied = false;
						for (int rIdx = 0; rIdx < nbRoots && !applied; rIdx++)
						{
							routes[emptyIdx].rootIds = {rIdx, rIdx};
							if (move1() || move2() || move9()) applied = true;
						}
						if (applied) continue;
					}
					else
					{
						if (move1()) continue; // RELOCATE
						if (move2()) continue; // RELOCATE
						if (move9()) continue; // 2-OPT*
					}
				}
			}
		}

		if (hasRootBounds)
		{
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nbTerminals > 0)
					moveChangeRoot(&routes[r]);
		}

		if (params.ap.useSwapStar == 1)
		{
			/* (SWAP*) MOVES (Vidal 2022) FILTERED BY GRANULAR-NEIGHBOR ROUTE ADJACENCY (as in PyVRP, Wouda et al. 2024) */
			activeRoutes.clear();
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nbTerminals > 0) activeRoutes.push_back(r);
			std::shuffle(activeRoutes.begin(), activeRoutes.end(), params.ran);
			for (int rU : activeRoutes)
			{
				routeU = &routes[rU];
				if (routeU->nbTerminals == 0) continue;
				int lastTestSWAPStarRouteU = routeU->whenLastTestedSWAPStar;
				routeU->whenLastTestedSWAPStar = nbMoves;
				if (++adjacentMark == INT_MAX)
				{
					std::fill(adjacentStamp.begin(), adjacentStamp.end(), 0);
					adjacentMark = 1;
				}
				adjacentStamp[rU] = adjacentMark;
				adjacentRoutes.clear();
				for (const Node * u = routeU->root->next; !u->isRoot; u = u->next)
				{
					for (int vIdx : params.correlatedVertices[u->cour])
					{
						const int rV = terminals[vIdx].route->cour;
						if (adjacentStamp[rV] != adjacentMark)
						{
							adjacentStamp[rV] = adjacentMark;
							if (rU < rV) adjacentRoutes.push_back(rV);
						}
					}
				}
				for (int rV : adjacentRoutes)
				{
					routeV = &routes[rV];
					if (routeU->nbTerminals > 0 && routeV->nbTerminals > 0
						&& (hasCrossings || loopID == 0 || std::max<int>(routeU->whenLastModified, routeV->whenLastModified)
							> lastTestSWAPStarRouteU))
						swapStar();
				}
			}
		}
	}

	// Register the solution produced by the LS in the individual
	exportIndividual(indiv);
	if (before && !indiv.eval.isFeasible) indiv = std::move(*before);
}

bool LocalSearch::repairCrossings(Individual & indiv)
{
	for (double factor = 0.1; indiv.eval.nbCrossings > 0 && factor < 30.; factor *= 3.)
		run(indiv, params.crossingRepairPenalties(factor));
	return indiv.eval.isFeasible;
}

void LocalSearch::setLocalVariablesRouteU()
{
	routeU = nodeU->route;
	nodeX = nodeU->next;
	nodeXNextIndex = nodeX->next->cour;
	nodeUIndex = nodeU->cour;
	nodeUPrevIndex = nodeU->prev->cour;
	nodeXIndex = nodeX->cour;
	loadU = params.d().inflow[nodeUIndex];
	loadX = params.d().inflow[nodeXIndex];
}

void LocalSearch::setLocalVariablesRouteV()
{
	routeV = nodeV->route;
	nodeY = nodeV->next;
	nodeYNextIndex = nodeY->next->cour;
	nodeVIndex = nodeV->cour;
	nodeVPrevIndex = nodeV->prev->cour;
	nodeYIndex = nodeY->cour;
	loadV = params.d().inflow[nodeVIndex];
	loadY = params.d().inflow[nodeYIndex];
	intraRouteMove = (routeU == routeV);
}

namespace
{

// Links of a change, as link indices, without the pairs that are not links and without the links that
// are both removed and added
template < class LinkOf >
void resolveLinks(const LinkChange & change, LinkOf linkOf, int (&removed)[8], int & nbRemoved, int (&added)[8], int & nbAdded)
{
	nbRemoved = 0;
	nbAdded = 0;
	for (int k = 0; k < change.nbRemoved; k++)
	{
		const int e = linkOf(change.removed[k][0], change.removed[k][1]);
		if (e >= 0) removed[nbRemoved++] = e;
	}
	for (int k = 0; k < change.nbAdded; k++)
	{
		const int e = linkOf(change.added[k][0], change.added[k][1]);
		if (e < 0) continue;
		bool isKept = false;
		for (int r = 0; r < nbRemoved && !isKept; r++)
			if (removed[r] == e)
			{
				removed[r] = removed[--nbRemoved];
				isKept = true;
			}
		if (!isKept) added[nbAdded++] = e;
	}
}

} // namespace

// With Rm the links removed and Ad those added (links both removed and added cancel out), and
// crossCount[e] the number of links of the current solution that cross e:
// - removing Rm loses the crossings of its links, sum over r in Rm of crossCount[r], except that a pair
//   of crossing links both in Rm is counted by each of them but is only one crossing: add one per such pair;
// - adding Ad gains, for each a in Ad, the links of the solution that cross a, crossCount[a], except
//   those that the move removes (subtract one per crossing pair of a in Ad and r in Rm), plus the
//   crossings between the added links themselves (one per crossing pair within Ad).
// A move changes at most 8 links, so the pairwise tests stay cheap.
int LocalSearch::crossingDelta(const LinkChange & change) const
{
	const ProblemData & data = params.d();
	int removed[8], added[8], nbRemoved, nbAdded;
	resolveLinks(change, [this](int a, int b) { return linkOf(a, b); }, removed, nbRemoved, added, nbAdded);
	auto isCrossing = [&](int e, int f) {
		return std::binary_search(data.conflicts.begin() + data.conflictStart[e], data.conflicts.begin() + data.conflictStart[e + 1], f);
	};
	int delta = 0;
	for (int r = 0; r < nbRemoved; r++)
	{
		delta -= crossCount[removed[r]];
		for (int s = r + 1; s < nbRemoved; s++)
			if (isCrossing(removed[r], removed[s])) delta++; // Counted once by each of the two
	}
	for (int a = 0; a < nbAdded; a++)
	{
		delta += crossCount[added[a]];
		for (int r = 0; r < nbRemoved; r++)
			if (isCrossing(added[a], removed[r])) delta--;
		for (int b = a + 1; b < nbAdded; b++)
			if (isCrossing(added[a], added[b])) delta++;
	}
	return delta;
}

void LocalSearch::activateLink(int e, int sign)
{
	const ProblemData & data = params.d();
	for (int k = data.conflictStart[e]; k < data.conflictStart[e + 1]; k++)
		crossCount[data.conflicts[k]] += sign;
}

void LocalSearch::applyLinkChange(const LinkChange & change)
{
	if (!hasCrossings) return;
	int removed[8], added[8], nbRemoved, nbAdded;
	resolveLinks(change, [this](int a, int b) { return linkOf(a, b); }, removed, nbRemoved, added, nbAdded);
	for (int r = 0; r < nbRemoved; r++) { activateLink(removed[r], -1); currentCrossings -= crossCount[removed[r]]; }
	for (int a = 0; a < nbAdded; a++) { currentCrossings += crossCount[added[a]]; activateLink(added[a], 1); }
}

void LocalSearch::commitMove(const LinkChange & change, double expectedDelta)
{
	nbMoves++; // Increment move counter before updating route data
	searchCompleted = false;
	updateRouteData(routeU);
	if (!intraRouteMove) updateRouteData(routeV);
	applyLinkChange(change);
#ifdef HGS_CHECK_MOVES
	runningCost += expectedDelta;
	const double actual = penalizedCostFromScratch();
	if (std::fabs(actual - runningCost) > 1.e-6 * (1. + std::fabs(actual)))
	{
		std::ostringstream message;
		message << "A move was priced at " << expectedDelta << " but changed the cost by " << actual - (runningCost - expectedDelta);
		throw std::logic_error(message.str());
	}
	runningCost = actual;
#else
	(void)expectedDelta;
#endif
}

bool LocalSearch::move1()
{
	if (nodeUIndex == nodeYIndex) return false; // V precedes U: nothing changes

	double delta = cost(nodeUPrevIndex, nodeXIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeUIndex, nodeXIndex)
		+ cost(nodeVIndex, nodeUIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	// The ends of the routes change only if U is an end of its route or V is the start or the end of its
	// route (see the class comment); the conditions of moves 2 to 6 follow the same reasoning
	if (nodeU->prev->isRoot || nodeX->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeU, 1);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeUIndex, nodeUIndex, 1);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeUIndex, nodeUIndex, 1);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeUIndex, nodeXIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUPrevIndex, nodeXIndex); change.add(nodeVIndex, nodeUIndex); change.add(nodeUIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU, routeV->load + loadU);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	insertNode(nodeU, nodeV);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move2()
{
	if (nodeU == nodeY || nodeV == nodeX || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVIndex, nodeUIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeX, 2);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeUIndex, nodeXIndex, 2);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeUIndex, nodeXIndex, 2);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeXIndex, nodeXNextIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUPrevIndex, nodeXNextIndex); change.add(nodeVIndex, nodeUIndex); change.add(nodeXIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU - loadX, routeV->load + loadU + loadX);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	insertNode(nodeU, nodeV);
	insertNode(nodeX, nodeU);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move3()
{
	if (nodeU == nodeY || nodeX == nodeV || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVIndex, nodeXIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeX, 2);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeXIndex, nodeUIndex, 2);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeXIndex, nodeUIndex, 2);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeXIndex, nodeXNextIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUPrevIndex, nodeXNextIndex); change.add(nodeVIndex, nodeXIndex); change.add(nodeUIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU - loadX, routeV->load + loadU + loadX);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	insertNode(nodeX, nodeV);
	insertNode(nodeU, nodeX);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move4()
{
	if (nodeUIndex == nodeVPrevIndex || nodeUIndex == nodeYIndex) return false; // U and V are adjacent

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeVIndex, nodeXIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeUIndex, nodeXIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeVIndex, nodeYIndex);
	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeUIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeUIndex : ends.last;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->isRoot || nodeV->prev->isRoot || nodeY->isRoot)
		delta += deltaFeedersAndGroups(swapped(endsOf(routeU)), swapped(endsOf(routeV)));

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeUIndex, nodeXIndex); change.remove(nodeVPrevIndex, nodeVIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUPrevIndex, nodeVIndex); change.add(nodeVIndex, nodeXIndex); change.add(nodeVPrevIndex, nodeUIndex); change.add(nodeUIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV - loadU, routeV->load + loadU - loadV);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	swapNode(nodeU, nodeV);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move5()
{
	if (nodeU == nodeV->prev || nodeX == nodeV->prev || nodeU == nodeY || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeVIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeVIndex, nodeYIndex);
	auto swapped = [&](RouteEnds ends, int dCount) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeXIndex : ends.last;
		ends.count += dCount;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->isRoot)
	{
		if (intraRouteMove) delta += deltaFeedersAndGroups(swapped(endsOf(routeU), 0), RouteEnds());
		else delta += deltaFeedersAndGroups(swapped(endsOf(routeU), -1), swapped(endsOf(routeV), 1));
	}

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeXIndex, nodeXNextIndex); change.remove(nodeVPrevIndex, nodeVIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUPrevIndex, nodeVIndex); change.add(nodeVIndex, nodeXNextIndex); change.add(nodeVPrevIndex, nodeUIndex); change.add(nodeXIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV - loadU - loadX, routeV->load + loadU + loadX - loadV);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	swapNode(nodeU, nodeV);
	insertNode(nodeX, nodeU);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move6()
{
	if (nodeX->isRoot || nodeY->isRoot || nodeY == nodeU->prev || nodeU == nodeY || nodeX == nodeV || nodeV == nodeX->next) return false;

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeYIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeXIndex, nodeYNextIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeYIndex, nodeYNextIndex);
	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeYIndex : (ends.last == nodeYIndex) ? nodeXIndex : ends.last;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->next->isRoot)
		delta += deltaFeedersAndGroups(swapped(endsOf(routeU)), swapped(endsOf(routeV)));

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUPrevIndex, nodeUIndex); change.remove(nodeXIndex, nodeXNextIndex); change.remove(nodeVPrevIndex, nodeVIndex); change.remove(nodeYIndex, nodeYNextIndex);
		change.add(nodeUPrevIndex, nodeVIndex); change.add(nodeYIndex, nodeXNextIndex); change.add(nodeVPrevIndex, nodeUIndex); change.add(nodeXIndex, nodeYNextIndex);
	}
	const double gain = maxCrossingGain(change);

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV + loadY - loadU - loadX, routeV->load + loadU + loadX - loadV - loadY);
	}
	if (!finishEvaluation(delta, change, gain)) return false;

	swapNode(nodeU, nodeV);
	swapNode(nodeX, nodeY);
	commitMove(change, delta);
	return true;
}

bool LocalSearch::move7()
{
	if (nodeU->position >= nodeV->position) return false;
	if (moveReverseSegment(nodeU, nodeV)) return true;
	// U first: reversing U to the node before V links U to V
	return nodeU->prev->isRoot && nodeV->prev != nodeU && moveReverseSegment(nodeU->prev, nodeV->prev);
}

bool LocalSearch::move8()
{
	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;
	double delta = cost(nodeUIndex, nodeVIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeUIndex, nodeXIndex) - cost(nodeVIndex, nodeYIndex);

	// Route U becomes its part up to U followed by the reversed part of route V up to V, and route V the
	// reversed part of route U after U followed by the part of route V after V
	const RouteEnds endsU = {oldU.first, nodeV->isRoot ? nodeUIndex : oldV.first, posU + posV};
	const int countV = (oldU.count - posU) + (oldV.count - posV);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{nodeX->isRoot ? nodeYIndex : oldU.last, nodeY->isRoot ? nodeXIndex : oldV.last, countV};
	delta += deltaFeedersAndGroups(endsU, endsV);

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUIndex, nodeXIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUIndex, nodeVIndex); change.add(nodeXIndex, nodeYIndex);
	}
	const double gain = maxCrossingGain(change);

	// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
	if (delta - gain >= maxInterRoutePenaltyGain()) return false;
	delta += deltaInterRouteLoads(nodeU->cumulatedLoad + nodeV->cumulatedLoad,
		routeU->load + routeV->load - nodeU->cumulatedLoad - nodeV->cumulatedLoad);
	if (!finishEvaluation(delta, change, gain)) return false;

	Node * rootU = routeU->root;
	Node * rootV = routeV->root;
	Node * rootUEnd = routeU->root->prev;
	Node * rootVEnd = routeV->root->prev;
	Node * rootVNext = rootV->next;

	Node * temp;
	Node * xx = nodeX;
	Node * vv = nodeV;

	while (!xx->isRoot)
	{
		temp = xx->next;
		xx->next = xx->prev;
		xx->prev = temp;
		xx->route = routeV;
		xx = temp;
	}

	while (!vv->isRoot)
	{
		temp = vv->prev;
		vv->prev = vv->next;
		vv->next = temp;
		vv->route = routeU;
		vv = temp;
	}

	nodeU->next = nodeV;
	nodeV->prev = nodeU;
	nodeX->next = nodeY;
	nodeY->prev = nodeX;

	if (nodeX->isRoot)
	{
		rootUEnd->next = rootU;
		rootUEnd->prev = rootVNext;
		rootUEnd->prev->next = rootUEnd;
		rootV->next = nodeY;
		nodeY->prev = rootV;
	}
	else if (nodeV->isRoot)
	{
		rootV->next = rootUEnd->prev;
		rootV->next->prev = rootV;
		rootV->prev = rootVEnd;
		rootUEnd->prev = nodeU;
		nodeU->next = rootUEnd;
	}
	else
	{
		rootV->next = rootUEnd->prev;
		rootV->next->prev = rootV;
		rootUEnd->prev = rootVNext;
		rootUEnd->prev->next = rootUEnd;
	}

	commitMove(change, delta);
	return true;
}

bool LocalSearch::move9()
{
	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;
	double delta = cost(nodeUIndex, nodeYIndex) + cost(nodeVIndex, nodeXIndex) - cost(nodeUIndex, nodeXIndex) - cost(nodeVIndex, nodeYIndex);

	// Route U becomes its part up to U followed by the part of route V after V, and route V its part up to
	// V followed by the part of route U after U
	const RouteEnds endsU = {oldU.first, nodeY->isRoot ? nodeUIndex : oldV.last, posU + (oldV.count - posV)};
	const int countV = posV + (oldU.count - posU);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{nodeV->isRoot ? nodeXIndex : oldV.first, nodeX->isRoot ? nodeVIndex : oldU.last, countV};
	delta += deltaFeedersAndGroups(endsU, endsV);

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(nodeUIndex, nodeXIndex); change.remove(nodeVIndex, nodeYIndex);
		change.add(nodeUIndex, nodeYIndex); change.add(nodeVIndex, nodeXIndex);
	}
	const double gain = maxCrossingGain(change);

	// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
	if (delta - gain >= maxInterRoutePenaltyGain()) return false;
	delta += deltaInterRouteLoads(nodeU->cumulatedLoad + routeV->load - nodeV->cumulatedLoad,
		nodeV->cumulatedLoad + routeU->load - nodeU->cumulatedLoad);
	if (!finishEvaluation(delta, change, gain)) return false;

	Node * rootU = routeU->root;
	Node * rootV = routeV->root;
	Node * rootUEnd = rootU->prev;
	Node * rootVEnd = rootV->prev;
	Node * rootUPred = rootUEnd->prev;

	Node * count = nodeY;
	while (!count->isRoot)
	{
		count->route = routeU;
		count = count->next;
	}

	count = nodeX;
	while (!count->isRoot)
	{
		count->route = routeV;
		count = count->next;
	}

	nodeU->next = nodeY;
	nodeY->prev = nodeU;
	nodeV->next = nodeX;
	nodeX->prev = nodeV;

	if (nodeX->isRoot)
	{
		rootUEnd->prev = rootVEnd->prev;
		rootUEnd->prev->next = rootUEnd;
		nodeV->next = rootVEnd;
		rootVEnd->prev = nodeV;
	}
	else
	{
		rootUEnd->prev = rootVEnd->prev;
		rootUEnd->prev->next = rootUEnd;
		rootVEnd->prev = rootUPred;
		rootVEnd->prev->next = rootVEnd;
	}

	commitMove(change, delta);
	return true;
}

bool LocalSearch::moveReverseSegment(Node * A, Node * B)
{
	Node * X = A->next;
	Node * Y = B->next;
	if (X == B) return false;

	Route * route = A->route;
	double delta = cost(A->cour, B->cour) + cost(X->cour, Y->cour) - cost(A->cour, X->cour) - cost(B->cour, Y->cour);
	if (A->isRoot || Y->isRoot)
	{
		RouteEnds ends = endsOf(route);
		if (A->isRoot) ends.first = B->cour;
		if (Y->isRoot) ends.last = X->cour;
		delta += feederCost(ends, route->rootIds) - route->feederCost;
	}

	LinkChange change;
	if (hasCrossings)
	{
		change.remove(A->cour, X->cour); change.remove(B->cour, Y->cour);
		change.add(A->cour, B->cour); change.add(X->cour, Y->cour);
	}
	if (!finishEvaluation(delta, change, maxCrossingGain(change))) return false;

	reverseSegment(X, B);
	routeU = route;
	intraRouteMove = true;
	commitMove(change, delta);
	return true;
}

// Multi-depot route reassignment (Vidal et al., 2012, Operations Research 60(3):611-624): tests reassigning
// an entire route to other roots, under the per-root feeder and capacity penalties: a radial subtree or a ring
// to each root, and, where rings may connect two roots, each end of a ring to each root.
bool LocalSearch::moveChangeRoot(Route * route)
{
	if (!hasRootBounds || route->nbTerminals == 0) return false;
	const RootPair oldRoots = route->rootIds;
	const RouteEnds ends = endsOf(route);
	RootPair bestRoots = oldRoots;
	double bestDelta = -moveEps;
	for (int r = 0; r < nbRoots; r++)
		for (int s = 0; s < nbRoots; s++)
		{
			const RootPair roots = {r, s};
			if (roots == oldRoots || (s != r && !(isRinged && data->ringsBetweenRoots))) continue;
			const double delta = feederCostForRoots(ends, roots) - route->feederCost + rootPenaltyChange([&](int sign) {
				rootLoads.add(*data, oldRoots, route->load, -sign);
				rootLoads.add(*data, roots, route->load, sign);
			});
			if (delta < bestDelta)
			{
				bestDelta = delta;
				bestRoots = roots;
			}
		}
	if (bestRoots == oldRoots) return false;

	rootLoads.add(*data, oldRoots, route->load, -1);
	rootLoads.add(*data, bestRoots, route->load, 1);
	rootPenaltyNow = rootPenalty();
	route->rootIds = bestRoots;
	route->feederCost = feederCostForRoots(ends, bestRoots);
	nbMoves++;
	searchCompleted = false;
	route->whenLastModified = nbMoves;
#ifdef HGS_CHECK_MOVES
	runningCost += bestDelta;
	const double actual = penalizedCostFromScratch();
	if (std::fabs(runningCost - actual) > 1.e-4 * (1. + std::fabs(actual)))
		throw std::logic_error("moveChangeRoot pricing mismatch");
#endif
	return true;
}

bool LocalSearch::swapStar()
{
	SwapStarElement myBestSwapStar;

	// Preprocessing insertion costs
	preprocessInsertions(routeU, routeV);
	preprocessInsertions(routeV, routeU);

	// Evaluating the moves
	const ProblemData & data = params.d();
	for (nodeU = routeU->root->next; !nodeU->isRoot; nodeU = nodeU->next)
	{
		for (nodeV = routeV->root->next; !nodeV->isRoot; nodeV = nodeV->next)
		{
			const double newLoadU = routeU->load + data.inflow[nodeV->cour] - data.inflow[nodeU->cour];
			const double newLoadV = routeV->load + data.inflow[nodeU->cour] - data.inflow[nodeV->cour];
			const double deltaPen = deltaInterRouteLoads(newLoadU, newLoadV);

			// Quick filter: possibly early elimination of many SWAP* due to the load penalties and bounds on insertion costs
			if (deltaPen + nodeU->deltaRemoval + nodeV->deltaRemoval <= 0)
			{
				SwapStarElement mySwapStar;
				mySwapStar.U = nodeU;
				mySwapStar.V = nodeV;

				// Evaluate best reinsertion cost of U in the route of V where V has been removed
				double extraV = getCheapestInsertSimultRemoval(nodeU, nodeV, mySwapStar.bestPositionU);

				// Evaluate best reinsertion cost of V in the route of U where U has been removed
				double extraU = getCheapestInsertSimultRemoval(nodeV, nodeU, mySwapStar.bestPositionV);

				// Evaluating final cost
				mySwapStar.moveCost = deltaPen + nodeU->deltaRemoval + extraU + nodeV->deltaRemoval + extraV;

				if (mySwapStar.moveCost < myBestSwapStar.moveCost)
					myBestSwapStar = mySwapStar;
			}
		}
	}

	// Including RELOCATE from nodeU towards routeV (costs nothing to include in the evaluation at this step since we already have the best insertion location)
	// Moreover, since the granularity criterion is different, this can lead to different improving moves
	for (nodeU = routeU->root->next; !nodeU->isRoot; nodeU = nodeU->next)
	{
		SwapStarElement mySwapStar;
		mySwapStar.U = nodeU;
		mySwapStar.bestPositionU = bestInsertTerminal[routeV->cour][nodeU->cour].bestLocation[0];
		mySwapStar.moveCost = nodeU->deltaRemoval + bestInsertTerminal[routeV->cour][nodeU->cour].bestCost[0]
			+ deltaInterRouteLoads(routeU->load - data.inflow[nodeU->cour], routeV->load + data.inflow[nodeU->cour]);

		if (mySwapStar.moveCost < myBestSwapStar.moveCost)
			myBestSwapStar = mySwapStar;
	}

	// Including RELOCATE from nodeV towards routeU
	for (nodeV = routeV->root->next; !nodeV->isRoot; nodeV = nodeV->next)
	{
		SwapStarElement mySwapStar;
		mySwapStar.V = nodeV;
		mySwapStar.bestPositionV = bestInsertTerminal[routeU->cour][nodeV->cour].bestLocation[0];
		mySwapStar.moveCost = bestInsertTerminal[routeU->cour][nodeV->cour].bestCost[0] + nodeV->deltaRemoval
			+ deltaInterRouteLoads(routeU->load + data.inflow[nodeV->cour], routeV->load - data.inflow[nodeV->cour]);

		if (mySwapStar.moveCost < myBestSwapStar.moveCost)
			myBestSwapStar = mySwapStar;
	}

	if (myBestSwapStar.moveCost > -moveEps) return false;

	// The evaluation above approximates the feeders when a move changes both an end of a route and its
	// neighbor, and ignores the crossings: the selected move is priced exactly before it is applied
	LinkChange change;
	const double delta = exactSwapStarCost(myBestSwapStar, change);
	if (delta > -moveEps) return false;

	// Applying the best move in case of improvement
	if (myBestSwapStar.bestPositionU != NULL) insertNode(myBestSwapStar.U, myBestSwapStar.bestPositionU);
	if (myBestSwapStar.bestPositionV != NULL) insertNode(myBestSwapStar.V, myBestSwapStar.bestPositionV);
	intraRouteMove = false;
	commitMove(change, delta);
	return true;
}

double LocalSearch::getCheapestInsertSimultRemoval(Node * U, Node * V, Node *& bestPosition)
{
	ThreeBestInsert * myBestInsert = &bestInsertTerminal[V->route->cour][U->cour];
	bool found = false;

	// Find best insertion in the route such that V is not next or pred (can only belong to the top three locations)
	bestPosition = myBestInsert->bestLocation[0];
	double bestCost = myBestInsert->bestCost[0];
	found = (bestPosition != V && bestPosition->next != V);
	if (!found && myBestInsert->bestLocation[1] != NULL)
	{
		bestPosition = myBestInsert->bestLocation[1];
		bestCost = myBestInsert->bestCost[1];
		found = (bestPosition != V && bestPosition->next != V);
		if (!found && myBestInsert->bestLocation[2] != NULL)
		{
			bestPosition = myBestInsert->bestLocation[2];
			bestCost = myBestInsert->bestCost[2];
			found = true;
		}
	}

	// Compute insertion in the place of V
	double costInPlace = cost(V->prev->cour, U->cour) + cost(U->cour, V->next->cour) - cost(V->prev->cour, V->next->cour);
	if (V->prev->isRoot || V->next->isRoot)
	{
		RouteEnds ends = afterRemoval(endsOf(V->route), V, V, 1);
		const double feederWithout = feederCost(ends, V->route->rootIds);
		costInPlace += feederCost(afterInsertion(ends, V->prev, U->cour, U->cour, 1), V->route->rootIds) - feederWithout;
	}
	if (!found || costInPlace < bestCost)
	{
		bestPosition = V->prev;
		bestCost = costInPlace;
	}

	return bestCost;
}

void LocalSearch::preprocessInsertions(Route * R1, Route * R2)
{
	bestInsertTerminal[R2->cour].resize(params.nbTerminals + 1);
	const RouteEnds ends1 = endsOf(R1), ends2 = endsOf(R2);
	for (Node * U = R1->root->next; !U->isRoot; U = U->next)
	{
		// Performs the preprocessing
		U->deltaRemoval = cost(U->prev->cour, U->next->cour) - cost(U->prev->cour, U->cour) - cost(U->cour, U->next->cour);
		if (U->prev->isRoot || U->next->isRoot)
			U->deltaRemoval += feederCost(afterRemoval(ends1, U, U, 1), R1->rootIds) - R1->feederCost;
		ThreeBestInsert & myBestInsert = bestInsertTerminal[R2->cour][U->cour];
		if (R2->whenLastModified > myBestInsert.whenLastCalculated)
		{
			myBestInsert.reset();
			myBestInsert.whenLastCalculated = nbMoves;
			// Insertion after the start of the route and after each of its terminals
			for (Node * V = R2->root; ; V = V->next)
			{
				double deltaCost = cost(V->cour, U->cour) + cost(U->cour, V->next->cour) - cost(V->cour, V->next->cour);
				if (V->isRoot || V->next->isRoot)
					deltaCost += feederCost(afterInsertion(ends2, V, U->cour, U->cour, 1), R2->rootIds) - R2->feederCost;
				myBestInsert.compareAndAdd(deltaCost, V);
				if (V->next->isRoot) break;
			}
		}
	}
}

double LocalSearch::sequenceCost(const std::vector < int > & sequence, RootPair roots) const
{
	if (sequence.empty()) return 0.;
	double linkCost = 0.;
	double load = params.d().inflow[sequence[0]];
	for (int k = 1; k < (int)sequence.size(); k++)
	{
		linkCost += cost(sequence[k - 1], sequence[k]);
		load += params.d().inflow[sequence[k]];
	}
	return linkCost + feederCost({sequence.front(), sequence.back(), (int)sequence.size()}, roots) + penaltyLoad(load);
}

double LocalSearch::exactSwapStarCost(const SwapStarElement & move, LinkChange & change)
{
	// The two routes after the move: U (if moved) goes after bestPositionU in route V, and V (if moved)
	// after bestPositionV in route U
	auto rebuild = [](const Route * route, const Node * removed, const Node * inserted, const Node * position) {
		std::vector < int > sequence;
		if (inserted != NULL && position == route->root) sequence.push_back(inserted->cour);
		for (const Node * node = route->root->next; !node->isRoot; node = node->next)
		{
			if (node != removed) sequence.push_back(node->cour);
			if (inserted != NULL && node == position) sequence.push_back(inserted->cour);
		}
		return sequence;
	};
	auto current = [](const Route * route) {
		std::vector < int > sequence;
		for (const Node * node = route->root->next; !node->isRoot; node = node->next) sequence.push_back(node->cour);
		return sequence;
	};
	const std::vector < int > newU = rebuild(routeU, move.U, move.V, move.bestPositionV);
	const std::vector < int > newV = rebuild(routeV, move.V, move.U, move.bestPositionU);

	double delta = sequenceCost(newU, routeU->rootIds) + sequenceCost(newV, routeV->rootIds)
		- (routeU->linkCost + routeU->feederCost + routeU->penalty)
		- (routeV->linkCost + routeV->feederCost + routeV->penalty);
	if (params.d().groupsMin > 0)
	{
		const int before = nbNonEmptyRoutes();
		const int after = before - (int)newU.empty() - (int)newV.empty();
		delta += penaltyGroups(after) - penaltyGroups(before);
	}
	if (hasRootBounds)
	{
		auto loadOf = [&](const std::vector < int > & sequence) {
			double load = 0.;
			for (int t : sequence) load += params.d().inflow[t];
			return load;
		};
		delta += deltaRootLoads(loadOf(newU), loadOf(newV));
	}

	// Links removed and added, as the differences between the pairs of consecutive terminals
	if (hasCrossings)
	{
		auto pairs = [](const std::vector < int > & a, const std::vector < int > & b) {
			std::vector < std::pair < int, int > > result;
			for (const std::vector < int > * sequence : {&a, &b})
				for (int k = 1; k < (int)sequence->size(); k++)
					result.emplace_back(std::min((*sequence)[k - 1], (*sequence)[k]), std::max((*sequence)[k - 1], (*sequence)[k]));
			std::sort(result.begin(), result.end());
			return result;
		};
		const auto before = pairs(current(routeU), current(routeV));
		const auto after = pairs(newU, newV);
		std::vector < std::pair < int, int > > removed, added;
		std::set_difference(before.begin(), before.end(), after.begin(), after.end(), std::back_inserter(removed));
		std::set_difference(after.begin(), after.end(), before.begin(), before.end(), std::back_inserter(added));
		if (removed.size() > 8 || added.size() > 8) throw std::logic_error("A SWAP* move changes more than 8 links: this should not occur in HGS");
		for (const auto & link : removed) change.remove(link.first, link.second);
		for (const auto & link : added) change.add(link.first, link.second);
		delta += penalties.crossing * crossingDelta(change);
	}
	return delta;
}

void LocalSearch::insertNode(Node * U, Node * V)
{
	U->prev->next = U->next;
	U->next->prev = U->prev;
	V->next->prev = U;
	U->prev = V;
	U->next = V->next;
	V->next = U;
	U->route = V->route;
}

void LocalSearch::swapNode(Node * U, Node * V)
{
	Node * myVPred = V->prev;
	Node * myVSuiv = V->next;
	Node * myUPred = U->prev;
	Node * myUSuiv = U->next;
	Route * myRouteU = U->route;
	Route * myRouteV = V->route;

	myUPred->next = V;
	myUSuiv->prev = V;
	myVPred->next = U;
	myVSuiv->prev = U;

	U->prev = myVPred;
	U->next = myVSuiv;
	V->prev = myUPred;
	V->next = myUSuiv;

	U->route = myRouteV;
	V->route = myRouteU;
}

void LocalSearch::reverseSegment(Node * first, Node * last)
{
	Node * before = first->prev;
	Node * after = last->next;
	for (Node * node = first; node != after; )
	{
		Node * temp = node->next;
		node->next = node->prev;
		node->prev = temp;
		node = temp;
	}
	before->next = last;
	last->prev = before;
	first->next = after;
	after->prev = first;
}

void LocalSearch::updateRouteData(Route * myRoute)
{
	const ProblemData & data = params.d();
	const bool wasNonEmpty = (myRoute->nbTerminals > 0);
	const double oldLoad = wasNonEmpty ? myRoute->load : 0.;
	int myplace = 0;
	double myload = 0.;
	double mylinkCost = 0.;

	Node * mynode = myRoute->root;
	mynode->position = 0;
	mynode->cumulatedLoad = 0.;

	bool firstIt = true;
	while (!mynode->isRoot || firstIt)
	{
		mynode = mynode->next;
		myplace++;
		mynode->position = myplace;
		mylinkCost += cost(mynode->prev->cour, mynode->cour);
		if (!mynode->isRoot)
		{
			myload += data.inflow[mynode->cour];
		}
		mynode->cumulatedLoad = myload;
		firstIt = false;
	}

	myRoute->load = myload;
	myRoute->linkCost = mylinkCost;
	myRoute->penalty = penaltyLoad(myload);
	myRoute->nbTerminals = myplace - 1;
	myRoute->first = myRoute->root->next->cour;
	myRoute->last = myRoute->root->prev->prev->cour;
	myRoute->feederCost = feederCost(endsOf(myRoute), myRoute->rootIds);
	// Remember "when" this route has been last modified (will be used to filter unnecessary move evaluations)
	myRoute->whenLastModified = nbMoves;

	const bool isNonEmpty = (myRoute->nbTerminals > 0);
	if (hasRootBounds)
	{
		addRoute(myRoute, oldLoad, -1);
		addRoute(myRoute, myload, 1);
		rootPenaltyNow = rootPenalty();
	}
	if (wasNonEmpty != isNonEmpty)
	{
		nbNonEmpty += isNonEmpty ? 1 : -1;
		if (!isNonEmpty && myRoute->cour < firstEmptyRoute) firstEmptyRoute = myRoute->cour;
	}
}

double LocalSearch::penalizedCostFromScratch() const
{
	const ProblemData & data = params.d();
	double total = 0.;
	int nbNonEmpty = 0;
	std::vector < int > next(params.nbTerminals + 1, 0);
	RootLoads loads;
	if (hasRootBounds) loads.reset(nbRoots);
	for (const Route & route : routes)
	{
		std::vector < int > sequence;
		double ld = 0.;
		for (const Node * node = route.root->next; !node->isRoot; node = node->next)
		{
			if (!sequence.empty()) next[sequence.back()] = node->cour;
			sequence.push_back(node->cour);
			ld += data.inflow[node->cour];
		}
		if (sequence.empty()) continue;
		next[sequence.back()] = 0;
		nbNonEmpty++;
		total += sequenceCost(sequence, route.rootIds);
		if (hasRootBounds) loads.add(data, route.rootIds, ld, 1);
	}
	total += penaltyGroups(nbNonEmpty);
	if (hasRootBounds) total += penalties.groups * loads.feederViolation(data) + penalties.load * loads.overflow(data);
	if (!hasCrossings) return total;
	int crossingEnds = 0;
	for (int i = 1; i <= params.nbTerminals; i++)
	{
		const int e = (next[i] == 0) ? -1 : linkOf(i, next[i]);
		if (e < 0) continue;
		for (int k = data.conflictStart[e]; k < data.conflictStart[e + 1]; k++)
		{
			const int f = data.conflicts[k];
			if (next[data.linkU[f]] == data.linkV[f] || next[data.linkV[f]] == data.linkU[f]) crossingEnds++;
		}
	}
	if (currentCrossings != crossingEnds / 2)
		throw std::logic_error("Incremental crossing count drifted: tracked " + std::to_string(currentCrossings)
			+ ", actual " + std::to_string(crossingEnds / 2));
	return total + penalties.crossing * (crossingEnds / 2);
}

void LocalSearch::resetSearchOrder()
{
	for (int i = 0; i < (int)orderNodes.size(); i++) orderNodes[i] = i + 1;
}

void LocalSearch::loadIndividual(const Individual & indiv)
{
	// Keep nbMoves monotonic across runs so routes[r].whenLastModified = nbMoves invalidates
	// cached SWAP* insertions in O(1) without clearing bestInsertTerminal.
	if (nbMoves > INT_MAX / 2)
	{
		nbMoves = 0;
		for (auto & row : bestInsertTerminal)
			for (auto & slot : row) slot.whenLastCalculated = -1;
	}
	nbMoves++;
	nbNonEmpty = 0;
	firstEmptyRoute = params.maxGroups;
	if (hasRootBounds) rootLoads.reset(nbRoots);
	for (int r = 0; r < params.maxGroups; r++)
	{
		Node * myRoot = &roots[r];
		Node * myRootEnd = &rootsEnd[r];
		Route * myRoute = &routes[r];
		myRoot->prev = myRootEnd;
		myRootEnd->next = myRoot;
		myRoute->rootIds = hasRootBounds ? indiv.chromRoot[r] : RootPair();
		if (!indiv.chromR[r].empty())
		{
			Node * myTerminal = &terminals[indiv.chromR[r][0]];
			myTerminal->route = myRoute;
			myTerminal->prev = myRoot;
			myRoot->next = myTerminal;
			for (int i = 1; i < (int)indiv.chromR[r].size(); i++)
			{
				Node * myTerminalPred = myTerminal;
				myTerminal = &terminals[indiv.chromR[r][i]];
				myTerminal->prev = myTerminalPred;
				myTerminalPred->next = myTerminal;
				myTerminal->route = myRoute;
			}
			myTerminal->next = myRootEnd;
			myRootEnd->prev = myTerminal;
			myRoute->nbTerminals = 0;
			updateRouteData(myRoute);
		}
		else
		{
			myRoot->next = myRootEnd;
			myRootEnd->prev = myRoot;
			myRoot->position = 0;
			myRoot->cumulatedLoad = 0.;
			myRootEnd->position = 1;
			myRootEnd->cumulatedLoad = 0.;
			myRoute->load = 0.;
			myRoute->linkCost = 0.;
			myRoute->penalty = 0.;
			myRoute->nbTerminals = 0;
			myRoute->first = 0;
			myRoute->last = 0;
			myRoute->feederCost = 0.;
			myRoute->whenLastModified = nbMoves;
			if (r < firstEmptyRoute) firstEmptyRoute = r;
		}
	}

	if (hasRootBounds) rootPenaltyNow = rootPenalty();

	// Crossing state of the links of the solution
	currentCrossings = 0;
	if (hasCrossings)
	{
		std::fill(crossCount.begin(), crossCount.end(), 0);
		for (const std::vector < int > & group : indiv.chromR)
			for (int k = 1; k < (int)group.size(); k++)
			{
				const int e = linkOf(group[k - 1], group[k]);
				if (e >= 0) { currentCrossings += crossCount[e]; activateLink(e, 1); }
			}
	}
#ifdef HGS_CHECK_MOVES
	runningCost = penalizedCostFromScratch();
#endif
}

void LocalSearch::exportIndividual(Individual & indiv)
{
	int out = 0;
	for (int r = 0; r < params.maxGroups; r++)
	{
		if (routes[r].nbTerminals == 0) continue;
		indiv.chromR[out].clear();
		for (Node * node = roots[r].next; !node->isRoot; node = node->next)
			indiv.chromR[out].push_back(node->cour);
		if (hasRootBounds) indiv.chromRoot[out] = routes[r].rootIds;
		out++;
	}
	for (int r = out; r < params.maxGroups; r++)
		indiv.chromR[r].clear();

	indiv.evaluateCompleteCost(params, hasCrossings ? currentCrossings : EvalIndiv::UNKNOWN_CROSSINGS);
}

LocalSearch::LocalSearch(Params & params) : params (params)
{
	nbMoves = 0;
	terminals = std::vector < Node >(params.nbTerminals + 1);
	routes = std::vector < Route >(params.maxGroups);
	roots = std::vector < Node >(params.maxGroups);
	rootsEnd = std::vector < Node >(params.maxGroups);
	bestInsertTerminal = std::vector < std::vector <ThreeBestInsert> >(params.maxGroups);
	data = params.data.get();
	if (data->hasCrossings) crossCount.assign(data->linkU.size(), 0);
	hasCrossings = data->hasCrossings;
	groupLoadMax = data->groupLoadMax;
	groupLoadMin = data->groupLoadMin;
	isRinged = (data->topology == Topology::Ringed);
	nbRoots = data->nbRoots;
	hasRootBounds = data->hasRootBounds;
	if (hasRootBounds) rootLoads.reset(nbRoots);
	stride = params.nbTerminals + 1;
	costMatrices = std::vector < CostMatrix >(3);
	activeRoutes.reserve(params.maxGroups);
	adjacentStamp.assign(params.maxGroups, 0);
	adjacentRoutes.reserve(params.maxGroups);

	for (int i = 0; i <= params.nbTerminals; i++)
	{
		terminals[i].cour = i;
		terminals[i].isRoot = false;
		terminals[i].whenLastTestedRI = -1;
	}
	for (int i = 0; i < params.maxGroups; i++)
	{
		routes[i].cour = i;
		routes[i].nbTerminals = 0;
		routes[i].whenLastTestedSWAPStar = -1;
		routes[i].root = &roots[i];
		roots[i].cour = 0;
		roots[i].isRoot = true;
		roots[i].route = &routes[i];
		rootsEnd[i].cour = 0;
		rootsEnd[i].isRoot = true;
		rootsEnd[i].route = &routes[i];
	}
	for (int i = 1 ; i <= params.nbTerminals ; i++) orderNodes.push_back(i);
}
