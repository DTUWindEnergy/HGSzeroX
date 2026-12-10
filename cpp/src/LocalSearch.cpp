#include "LocalSearch.h"
#include <iterator>
#include <stdexcept>

void LocalSearch::selectCostMatrix()
{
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
}

template < bool HasCrossings, bool ArmPriced >
void LocalSearch::runRISweep(const std::vector < int > & nodeList, bool tryEmpty, bool ignoreWhenLastModified)
{
	for (int uIdx : nodeList)
	{
		nodeU = &terminals[uIdx];
		const int lastTestRINodeU = nodeU->whenLastTestedRI;
		nodeU->whenLastTestedRI = nbMoves;
		bool uLoaded = false;
		for (int posV = 0; posV < (int)params.correlatedVertices[uIdx].size(); posV++)
		{
			nodeV = &terminals[params.correlatedVertices[uIdx][posV]];
			if (ignoreWhenLastModified || std::max<int>(nodeU->route->whenLastModified, nodeV->route->whenLastModified) > lastTestRINodeU)
			{
				if (!uLoaded) { setLocalVariablesRouteU<HasCrossings>(); uLoaded = true; }
				setLocalVariablesRouteV<HasCrossings>();
				if (move1<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
				if (move2<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
				if (move3<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
				if (nodeUIndex <= nodeVIndex && move4<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // SWAP
				if (move5<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // SWAP
				if (nodeUIndex <= nodeVIndex && move6<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // SWAP
				if (intraRouteMove && move7<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT
				if (!intraRouteMove && nodeUIndex <= nodeVIndex && move8<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*
				if (!intraRouteMove && nodeUIndex <= nodeVIndex && move9<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*

				// Trying moves that insert nodeU directly after the root
				if (nodeV->prev->isRoot)
				{
					nodeV = nodeV->prev;
					setLocalVariablesRouteV<HasCrossings>();
					if (move1<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
					if (move2<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
					if (move3<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
					if (!intraRouteMove && move8<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*
					if (!intraRouteMove && move9<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*
				}
			}
		}

		/* MOVES INVOLVING AN EMPTY ROUTE -- NOT TESTED IN THE FIRST LOOP TO AVOID INCREASING TOO MUCH THE NUMBER OF GROUPS */
		if (tryEmpty)
		{
			const Route * rU = nodeU->route;
			if (!hasRootBounds && (rU->nbTerminals <= 1
				|| (loopID >= 2 && data->groupsMin == 0 && rU->whenLastModified <= lastTestRINodeU
					&& lastEmptyCreatedMove <= lastTestRINodeU)))
				continue;
			const int emptyIdx = findFirstEmptyRoute();
			if (emptyIdx >= 0)
			{
				if (!uLoaded) { setLocalVariablesRouteU<HasCrossings>(); uLoaded = true; }
				nodeV = routes[emptyIdx].root;
				setLocalVariablesRouteV<HasCrossings>();
				if (hasRootBounds)
				{
					bool applied = false;
					for (int rIdx = 0; rIdx < nbRoots && !applied; rIdx++)
					{
						routes[emptyIdx].rootIds = {rIdx, rIdx};
						if (move1<HasCrossings, ArmPriced>() || move2<HasCrossings, ArmPriced>() || move9<HasCrossings, ArmPriced>()) applied = true;
					}
					if (applied) continue;
				}
				else
				{
					if (move1<HasCrossings, ArmPriced>()) continue; // RELOCATE
					if (move2<HasCrossings, ArmPriced>()) continue; // RELOCATE
					if (move9<HasCrossings, ArmPriced>()) continue; // 2-OPT*
				}
			}
		}
	}
}

void LocalSearch::runSwapStarSweep(const std::vector < int > & routeList, bool ignoreWhenLastModified)
{
	// Mark routes in routeList so pairs (rU, rV) with both in routeList are tested once (rU < rV),
	// while pairs with only rU in routeList are still tested.
	const int inListMark = nextStamp(repairRouteStamp, repairMark);
	for (int r : routeList) repairRouteStamp[r] = inListMark;

	for (int rU : routeList)
	{
		routeU = &routes[rU];
		if (routeU->nbTerminals == 0) continue;
		const int lastTestSWAPStarRouteU = routeU->whenLastTestedSWAPStar;
		routeU->whenLastTestedSWAPStar = nbMoves;
		nextStamp(adjacentStamp, adjacentMark);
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
					if (repairRouteStamp[rV] != inListMark || rU < rV)
						adjacentRoutes.push_back(rV);
				}
			}
		}
		for (int rV : adjacentRoutes)
		{
			routeV = &routes[rV];
			if (routeU->nbTerminals > 0 && routeV->nbTerminals > 0
				&& (ignoreWhenLastModified || std::max<int>(routeU->whenLastModified, routeV->whenLastModified)
					> lastTestSWAPStarRouteU))
				swapStar();
		}
	}
}

void LocalSearch::run(Individual & indiv, const Penalties & penalties)
{
	ArmScope armScope(*this, data->armCapacity > 0, data->armCapacity > 0);
	this->penalties = penalties;
	updateMoveEps();
	hasCrossings = params.d().hasCrossings && penalties.crossing > 0.;
	selectCostMatrix();
	// The arm overflow is priced at penalties.load, which may be low enough to trade it for length: keep a
	// feasible individual if the search loses its feasibility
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

	runFullSearch();

	// Register the solution produced by the LS in the individual
	exportIndividual(indiv);
	if (before && !indiv.eval.isFeasible) indiv = std::move(*before);
}

void LocalSearch::runFullSearch()
{
	searchCompleted = false;
	for (loopID = 0; !searchCompleted; loopID++)
	{
		if (loopID >= 1) // Allows at least two loops since some moves involving empty routes are not checked at the first loop
			searchCompleted = true;

		/* CLASSICAL ROUTE IMPROVEMENT (RI) MOVES SUBJECT TO A PROXIMITY RESTRICTION */
		if (hasCrossings) runRISweep<true>(orderNodes, loopID > 0, loopID == 0);
		else if (armPriced) runRISweep<false, true>(orderNodes, loopID > 0, loopID == 0);
		else runRISweep<false>(orderNodes, loopID > 0, loopID == 0);

		if (hasRootBounds)
		{
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nbTerminals > 0)
					moveChangeRoot(&routes[r]);
		}

		if (params.ap.useSwapStar == 1 && (!hasCrossings || currentCrossings == 0))
		{
			/* (SWAP*) MOVES (Vidal 2022) FILTERED BY GRANULAR-NEIGHBOR ROUTE ADJACENCY (as in PyVRP, Wouda et al. 2024) */
			activeRoutes.clear();
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nbTerminals > 0) activeRoutes.push_back(r);
			std::shuffle(activeRoutes.begin(), activeRoutes.end(), params.ran);
			runSwapStarSweep(activeRoutes, loopID == 0);
		}
	}
}

int LocalSearch::nextStamp(std::vector < int > & stamps, int & mark)
{
	if (++mark == INT_MAX)
	{
		std::fill(stamps.begin(), stamps.end(), 0);
		mark = 1;
	}
	return mark;
}

void LocalSearch::addNeighborRoutes(int nbBase, int mark)
{
	for (int i = 0; i < nbBase; i++)
	{
		const Route & rt = routes[repairRoutes[i]];
		for (const Node * u = rt.root->next; !u->isRoot; u = u->next)
		{
			for (int vIdx : params.correlatedVertices[u->cour])
			{
				const int rV = terminals[vIdx].route->cour;
				if (repairRouteStamp[rV] != mark && routes[rV].nbTerminals > 0)
				{
					repairRouteStamp[rV] = mark;
					repairRoutes.push_back(rV);
				}
			}
		}
	}
}

void LocalSearch::collectRepairNodes()
{
	repairNodes.clear();
	for (int r : repairRoutes)
		for (const Node * u = routes[r].root->next; !u->isRoot; u = u->next)
			repairNodes.push_back(u->cour);
	std::shuffle(repairNodes.begin(), repairNodes.end(), params.ran);
}

bool LocalSearch::repairInfeasible(Individual & indiv, const Penalties & repairPenalties)
{
	if (indiv.eval.isSearchFeasible) return true;
	ArmScope armScope(*this, data->armCapacity > 0, data->armCapacity > 0);

	this->penalties = repairPenalties;
	updateMoveEps();
	hasCrossings = false;
	selectCostMatrix();

	std::unique_ptr<Individual> before;
	if (data->armCapacity && indiv.eval.isFeasible) before = std::make_unique<Individual>(indiv);
	loadIndividual(indiv);

	// Groups shortfall can be fixed by splitting any route, so run full LS directly
	if (nbNonEmpty < data->groupsMin)
	{
		run(indiv, repairPenalties);
		return indiv.eval.isSearchFeasible;
	}

	auto isRouteViolated = [&](int r) -> bool {
		const Route & rt = routes[r];
		if (rt.nbTerminals == 0) return false;
		if (rt.penalty > 0.) return true;
		// A root whose feeders are out of bounds, or that may take more load than its capacity
		auto isRootViolated = [&](int r) {
			double load = rootLoads.fixedLoad[r];
			for (int s = 0; s < nbRoots; s++) load += rootLoads.freeLoad[size_t(std::min(r, s)) * nbRoots + std::max(r, s)];
			return load > data->rootCapacity[r] || rootLoads.feeders[r] < data->rootFeedersMin[r] || rootLoads.feeders[r] > data->rootFeedersMax[r];
		};
		if (hasRootBounds && rootPenaltyNow > 0. && (isRootViolated(rt.rootIds.first) || isRootViolated(rt.rootIds.last)))
			return true;
		// Check feeder availability
		auto isAvailable = [&](int end, int root) { return data->isFeederAvailable[size_t(end) * size_t(nbRoots) + size_t(root)] != 0; };
		if (isRinged)
		{
			if (hasRootBounds ? !isAvailable(rt.first, rt.rootIds.first) || !isAvailable(rt.last, rt.rootIds.last)
				: !data->hasAvailableFeeder[rt.first] || !data->hasAvailableFeeder[rt.last])
				return true;
		}
		else if (hasRootBounds)
		{
			if (!isAvailable(rt.first, rt.rootIds.first) && !isAvailable(rt.last, rt.rootIds.first))
				return true;
		}
		else if (!data->hasAvailableFeeder[rt.first] && !data->hasAvailableFeeder[rt.last])
			return true;

		// Check internal link availability
		for (const Node * u = rt.root->next; !u->next->isRoot; u = u->next)
			if (linkOf(u->cour, u->next->cour) == -1) return true;
		return false;
	};

	const int startMoves = nbMoves;
	for (int r = 0; r < params.maxGroups; r++)
		routes[r].whenLastTestedSWAPStar = startMoves;

	const int mark = nextStamp(repairRouteStamp, repairMark);
	repairRoutes.clear();
	for (int r = 0; r < params.maxGroups; r++)
	{
		if (isRouteViolated(r))
		{
			repairRouteStamp[r] = mark;
			repairRoutes.push_back(r);
		}
	}

	// If no route violation was detected (e.g. only weighted-ring armCapacity), fall back to full LS
	if (repairRoutes.empty())
	{
		run(indiv, repairPenalties);
		return indiv.eval.isSearchFeasible;
	}

	// Expand scope by 1-hop granular neighbor routes
	addNeighborRoutes((int)repairRoutes.size(), mark);
	collectRepairNodes();

	searchCompleted = false;
	for (loopID = 0; !searchCompleted; loopID++)
	{
		if (loopID >= 1) searchCompleted = true;
		if (armPriced) runRISweep<false, true>(repairNodes, loopID > 0, loopID == 0);
		else runRISweep<false>(repairNodes, loopID > 0, loopID == 0);
		if (hasRootBounds)
		{
			for (int r : repairRoutes)
				if (routes[r].nbTerminals > 0)
					moveChangeRoot(&routes[r]);
		}
		if (params.ap.useSwapStar == 1)
			runSwapStarSweep(repairRoutes, loopID == 0);
	}

	// Rare fallback: if any violation remains (e.g. multi-hop capacity cascade), run full-graph sweep
	bool stillViolated = (nbNonEmpty < data->groupsMin);
	if (!stillViolated)
	{
		for (int r = 0; r < params.maxGroups; r++)
			if (isRouteViolated(r)) { stillViolated = true; break; }
	}
	if (stillViolated)
	{
		std::shuffle(orderNodes.begin(), orderNodes.end(), params.ran);
		runFullSearch();
	}

	exportIndividual(indiv);
	if (before && !indiv.eval.isFeasible) indiv = std::move(*before);
	return indiv.eval.isSearchFeasible;
}

bool LocalSearch::repairCrossings(Individual & indiv)
{
	if (!params.d().hasCrossings || indiv.eval.nbCrossings <= 0)
		return indiv.eval.isFeasible;

	this->penalties = params.crossingRepairPenalties();
	hasCrossings = true;
	selectCostMatrix();
	ArmScope armScope(*this, data->armCapacity > 0, false);

	std::unique_ptr<Individual> before;
	if (data->armCapacity && indiv.eval.isFeasible) before = std::make_unique<Individual>(indiv);
	loadIndividual(indiv);

	const int startMoves = nbMoves;
	for (int r = 0; r < params.maxGroups; r++)
		routes[r].whenLastTestedSWAPStar = startMoves;

	// Collect routes currently containing a crossing link (plus optional 1-hop granular neighbor routes)
	// and populate repairNodes with crossing-link endpoints first.
	auto collectCrossingScope = [&](bool includeNeighbors) {
		const int mark = nextStamp(repairRouteStamp, repairMark);
		repairRoutes.clear();
		for (int r = 0; r < params.maxGroups; r++)
		{
			if (routes[r].nbTerminals < 2) continue;
			for (const Node * u = routes[r].root->next; !u->next->isRoot; u = u->next)
			{
				const int e = linkOf(u->cour, u->next->cour);
				if (e >= 0 && crossCount[e] > 0)
				{
					repairRouteStamp[r] = mark;
					repairRoutes.push_back(r);
					break;
				}
			}
		}
		if (includeNeighbors) addNeighborRoutes((int)repairRoutes.size(), mark);
		collectRepairNodes();
		std::stable_partition(repairNodes.begin(), repairNodes.end(), [&](int i) {
			const Node & node = terminals[i];
			return edgeCrossCount(node.prev->cour, i) > 0 || edgeCrossCount(i, node.next->cour) > 0;
		});
	};

	// Phase A: in-place crossing-scoped escalation (no reload/export between factors)
	for (double factor = 0.1; currentCrossings > 0 && factor < 30.; factor *= 3.)
	{
		this->penalties.crossing = factor * data->maxLength;
		updateMoveEps();
#ifdef HGS_CHECK_MOVES
		runningCost = penalizedCostFromScratch();
#endif
		// From the third step on, the scope also takes the routes next to the crossing ones, whose
		// terminals may make room for the moves that remove the crossings
		const bool wide = (factor >= 0.85);
		collectCrossingScope(wide);
		if (repairNodes.empty()) break;

		searchCompleted = false;
		for (loopID = 0; !searchCompleted && currentCrossings > 0; loopID++)
		{
			if (loopID >= 1) searchCompleted = true;
			const int movesBefore = nbMoves;
			runRISweep<true>(repairNodes, loopID > 0, loopID == 0);
			if (hasRootBounds && currentCrossings > 0)
			{
				for (int r : repairRoutes)
					if (routes[r].nbTerminals > 0)
						moveChangeRoot(&routes[r]);
			}

			if (nbMoves != movesBefore && currentCrossings > 0)
			{
				// Refresh scope to include any newly modified / crossing routes
				collectCrossingScope(wide);
			}
		}
	}

	// Phase B: dirty-route crossing-guarded polish (only routes modified during Phase A and their neighbors)
	if (nbMoves > startMoves)
	{
		const int mark = nextStamp(repairRouteStamp, repairMark);
		repairRoutes.clear();
		for (int r = 0; r < params.maxGroups; r++)
		{
			if (routes[r].nbTerminals > 0 && routes[r].whenLastModified > startMoves)
			{
				repairRouteStamp[r] = mark;
				repairRoutes.push_back(r);
			}
		}
		addNeighborRoutes((int)repairRoutes.size(), mark);
		collectRepairNodes();
		for (int i : repairNodes) terminals[i].whenLastTestedRI = startMoves;

		searchCompleted = false;
		for (loopID = 0; !searchCompleted; loopID++)
		{
			if (loopID >= 1) searchCompleted = true;
			runRISweep<true>(repairNodes, loopID > 0, false);
			if (hasRootBounds)
			{
				for (int r : repairRoutes)
					if (routes[r].nbTerminals > 0 && routes[r].whenLastModified > startMoves)
						moveChangeRoot(&routes[r]);
			}
			if (params.ap.useSwapStar == 1 && currentCrossings == 0)
				runSwapStarSweep(repairRoutes, false);
		}
	}

	exportIndividual(indiv);
	if (before && !indiv.eval.isFeasible) indiv = std::move(*before);
	return indiv.eval.isFeasible;
}

template < bool HasCrossings >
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
	if constexpr (HasCrossings)
	{
		if (currentCrossings > 0)
		{
			crossPrevU = edgeCrossCount(nodeUPrevIndex, nodeUIndex);
			crossNextU = edgeCrossCount(nodeUIndex, nodeXIndex);
			crossNextXU = edgeCrossCount(nodeXIndex, nodeXNextIndex);
		}
		else
		{
			crossPrevU = crossNextU = crossNextXU = 0;
		}
	}
}

template < bool HasCrossings >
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
	if constexpr (HasCrossings)
	{
		if (currentCrossings > 0)
		{
			crossPrevV = edgeCrossCount(nodeVPrevIndex, nodeVIndex);
			crossNextV = edgeCrossCount(nodeVIndex, nodeYIndex);
			crossNextYV = edgeCrossCount(nodeYIndex, nodeYNextIndex);
		}
		else
		{
			crossPrevV = crossNextV = crossNextYV = 0;
		}
	}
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
		const int beg = data.conflictStart[e], end = data.conflictStart[e + 1];
		if (beg == end) return false;
		return std::binary_search(data.conflicts.begin() + beg, data.conflicts.begin() + end, f);
	};
	int delta = 0;
	if (currentCrossings > 0)
	{
		for (int r = 0; r < nbRemoved; r++)
		{
			const int er = removed[r];
			const int cr = crossCount[er];
			if (cr == 0) continue;
			delta -= cr;
			for (int s = r + 1; s < nbRemoved; s++)
				if (crossCount[removed[s]] > 0 && isCrossing(er, removed[s])) delta++; // Counted once by each of the two
		}
	}
	for (int a = 0; a < nbAdded; a++)
	{
		const int ea = added[a];
		if (data.conflictStart[ea] == data.conflictStart[ea + 1]) continue;
		delta += crossCount[ea];
		if (crossCount[ea] > 0)
		{
			for (int r = 0; r < nbRemoved; r++)
				if (isCrossing(ea, removed[r])) delta--;
		}
		for (int b = a + 1; b < nbAdded; b++)
			if (isCrossing(ea, added[b])) delta++;
	}
	return delta;
}

void LocalSearch::activateLink(int e, int sign, bool markAffected)
{
	const ProblemData & data = params.d();
	for (int k = data.conflictStart[e]; k < data.conflictStart[e + 1]; k++)
	{
		const int f = data.conflicts[k];
		crossCount[f] += sign;
		if (markAffected)
		{
			terminals[data.linkU[f]].route->whenLastModified = nbMoves;
			terminals[data.linkV[f]].route->whenLastModified = nbMoves;
		}
	}
}

void LocalSearch::applyLinkChange(const LinkChange & change)
{
	if (!hasCrossings) return;
	int removed[8], added[8], nbRemoved, nbAdded;
	resolveLinks(change, [this](int a, int b) { return linkOf(a, b); }, removed, nbRemoved, added, nbAdded);
	for (int r = 0; r < nbRemoved; r++) { activateLink(removed[r], -1); currentCrossings -= crossCount[removed[r]]; }
	for (int a = 0; a < nbAdded; a++) { currentCrossings += crossCount[added[a]]; activateLink(added[a], 1); }
}

template < bool HasCrossings >
bool LocalSearch::commitMove(const LinkChange & change, double expectedDelta)
{
	nbMoves++; // Increment move counter before updating route data
	updateRouteData(routeU);
	if (!intraRouteMove) updateRouteData(routeV);
	// Arm overflows are whole numbers of inflow units (see armOverflow), so the guard compares them exactly
	const double armDelta = armGuard ? armRouteU->armOver + (armRouteV ? armRouteV->armOver : 0.) - armOverflowBefore : 0.;
	if (armGuard && (armPriced ? expectedDelta + penalties.load * armDelta > -moveEps : armDelta > 0.))
	{
		// The routes go back to their sequences, and to their modification times since they are unchanged
		restoreRoute(armRouteU, armSequenceU, armModifiedU);
		if (armRouteV) restoreRoute(armRouteV, armSequenceV, armModifiedV);
#ifdef HGS_CHECK_MOVES
		{
			const double actual = penalizedCostFromScratch();
			if (std::fabs(actual - runningCost) > 1.e-6 * (1. + std::fabs(actual)))
				throw std::logic_error("A reverted move left the cost changed by " + std::to_string(actual - runningCost));
		}
#endif
		return false;
	}
	searchCompleted = false;
	if constexpr (HasCrossings) applyLinkChange(change);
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
	if constexpr (!HasCrossings) (void)change;
#endif
	return true;
}

double LocalSearch::armOverflow(const Route * route) const
{
	if (route->nbTerminals == 0) return 0.;
	// The imbalance of the arms is unimodal along the route (see optimalRingSplit in Individual.cpp). With
	// integer inflows it has the parity of the load, so the larger arm and the overflow are whole numbers.
	const double load = route->load;
	double imbalance = load;
	for (const Node * u = route->root->next; !u->isRoot; u = u->next)
	{
		const double difference = std::abs(2. * u->cumulatedLoad - load);
		if (difference > imbalance) break;
		imbalance = difference;
	}
	return std::max(0., (load + imbalance) / 2. - data->armCapacity);
}

void LocalSearch::armSnapshot(Route * rU, Route * rV)
{
	if (rV == rU) rV = NULL;
	armRouteU = rU;
	armRouteV = rV;
	armSequenceU.clear();
	for (const Node * u = rU->root->next; !u->isRoot; u = u->next) armSequenceU.push_back(u->cour);
	armModifiedU = rU->whenLastModified;
	armOverflowBefore = armOverflow(rU);
	if (rV)
	{
		armSequenceV.clear();
		for (const Node * u = rV->root->next; !u->isRoot; u = u->next) armSequenceV.push_back(u->cour);
		armModifiedV = rV->whenLastModified;
		armOverflowBefore += armOverflow(rV);
	}
}

void LocalSearch::restoreRoute(Route * route, const std::vector < int > & sequence, int whenLastModified)
{
	Node * pred = route->root;
	for (int t : sequence)
	{
		Node * node = &terminals[t];
		node->route = route;
		node->prev = pred;
		pred->next = node;
		pred = node;
	}
	Node * rootEnd = route->root->prev;
	pred->next = rootEnd;
	rootEnd->prev = pred;
	updateRouteData(route);
	route->whenLastModified = whenLastModified;
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move1()
{
	if (nodeUIndex == nodeYIndex) return false; // V precedes U: nothing changes

	double delta = cost(nodeUPrevIndex, nodeXIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeUIndex, nodeXIndex)
		+ cost(nodeVIndex, nodeUIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextU + crossNextV) : 0.) + armGain;

	// The ends of the routes change only if U is an end of its route or V is the start or the end of its
	// route (see the class comment); the conditions of moves 2 to 6 follow the same reasoning
	if (nodeU->prev->isRoot || nodeX->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeU, 1);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeUIndex, nodeUIndex, 1);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeUIndex, nodeUIndex, 1);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	if (!intraRouteMove)
	{
		// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU, routeV->load + loadU);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeUIndex, nodeXIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUPrevIndex, nodeXIndex); c.add(nodeVIndex, nodeUIndex); c.add(nodeUIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	insertNode(nodeU, nodeV);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move2()
{
	if (nodeU == nodeY || nodeV == nodeX || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVIndex, nodeUIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextXU + crossNextV) : 0.) + armGain;

	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeX, 2);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeUIndex, nodeXIndex, 2);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeUIndex, nodeXIndex, 2);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU - loadX, routeV->load + loadU + loadX);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeXIndex, nodeXNextIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUPrevIndex, nodeXNextIndex); c.add(nodeVIndex, nodeUIndex); c.add(nodeXIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	insertNode(nodeU, nodeV);
	insertNode(nodeX, nodeU);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move3()
{
	if (nodeU == nodeY || nodeX == nodeV || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVIndex, nodeXIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextXU + crossNextV) : 0.) + armGain;

	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->isRoot || nodeY->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeX, 2);
		RouteEnds endsV;
		if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeXIndex, nodeUIndex, 2);
		else endsV = afterInsertion(endsOf(routeV), nodeV, nodeXIndex, nodeUIndex, 2);
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load - loadU - loadX, routeV->load + loadU + loadX);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeXIndex, nodeXNextIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUPrevIndex, nodeXNextIndex); c.add(nodeVIndex, nodeXIndex); c.add(nodeUIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	insertNode(nodeX, nodeV);
	insertNode(nodeU, nodeX);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move4()
{
	if (nodeUIndex == nodeVPrevIndex || nodeUIndex == nodeYIndex) return false; // U and V are adjacent

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeVIndex, nodeXIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeUIndex, nodeXIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeUIndex, nodeYIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextU + crossPrevV + crossNextV) : 0.) + armGain;

	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeUIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeUIndex : ends.last;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->isRoot || nodeV->prev->isRoot || nodeY->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		delta += deltaFeedersAndGroups(swapped(endsOf(routeU)), swapped(endsOf(routeV)));
	}

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV - loadU, routeV->load + loadU - loadV);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeUIndex, nodeXIndex); c.remove(nodeVPrevIndex, nodeVIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUPrevIndex, nodeVIndex); c.add(nodeVIndex, nodeXIndex); c.add(nodeVPrevIndex, nodeUIndex); c.add(nodeUIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	swapNode(nodeU, nodeV);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move5()
{
	if (nodeU == nodeV->prev || nodeX == nodeV->prev || nodeU == nodeY || nodeX->isRoot) return false;

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeVIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextXU + crossPrevV + crossNextV) : 0.) + armGain;

	auto swapped = [&](RouteEnds ends, int dCount) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeXIndex : ends.last;
		ends.count += dCount;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		if (intraRouteMove) delta += deltaFeedersAndGroups(swapped(endsOf(routeU), 0), RouteEnds());
		else delta += deltaFeedersAndGroups(swapped(endsOf(routeU), -1), swapped(endsOf(routeV), 1));
	}

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV - loadU - loadX, routeV->load + loadU + loadX - loadV);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeXIndex, nodeXNextIndex); c.remove(nodeVPrevIndex, nodeVIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUPrevIndex, nodeVIndex); c.add(nodeVIndex, nodeXNextIndex); c.add(nodeVPrevIndex, nodeUIndex); c.add(nodeXIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	swapNode(nodeU, nodeV);
	insertNode(nodeX, nodeU);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move6()
{
	if (nodeX->isRoot || nodeY->isRoot || nodeY == nodeU->prev || nodeU == nodeY || nodeX == nodeV || nodeV == nodeX->next) return false;

	double delta = cost(nodeUPrevIndex, nodeVIndex) + cost(nodeYIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex)
		+ cost(nodeVPrevIndex, nodeUIndex) + cost(nodeXIndex, nodeYNextIndex) - cost(nodeVPrevIndex, nodeVIndex) - cost(nodeYIndex, nodeYNextIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextXU + crossPrevV + crossNextYV) : 0.) + armGain;

	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeYIndex : (ends.last == nodeYIndex) ? nodeXIndex : ends.last;
		return ends;
	};
	if (nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->next->isRoot)
	{
		if (!intraRouteMove && !hasRootBounds && routeV->nbTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
			return false;
		delta += deltaFeedersAndGroups(swapped(endsOf(routeU)), swapped(endsOf(routeV)));
	}

	if (!intraRouteMove)
	{
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		delta += deltaInterRouteLoads(routeU->load + loadV + loadY - loadU - loadX, routeV->load + loadU + loadX - loadV - loadY);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeXIndex, nodeXNextIndex); c.remove(nodeVPrevIndex, nodeVIndex); c.remove(nodeYIndex, nodeYNextIndex);
		c.add(nodeUPrevIndex, nodeVIndex); c.add(nodeYIndex, nodeXNextIndex); c.add(nodeVPrevIndex, nodeUIndex); c.add(nodeXIndex, nodeYNextIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

	swapNode(nodeU, nodeV);
	swapNode(nodeX, nodeY);
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move7()
{
	if (nodeU->position >= nodeV->position) return false;
	if (moveReverseSegment<HasCrossings, ArmPriced>(nodeU, nodeV)) return true;
	// U first: reversing U to the node before V links U to V
	return nodeU->prev->isRoot && nodeV->prev != nodeU && moveReverseSegment<HasCrossings, ArmPriced>(nodeU->prev, nodeV->prev);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move8()
{
	// With U last in its route and V the start of its route, the routes would not change (the move is never
	// improving, but it reaches commitMove when arm overflow is priced)
	if (nodeX->isRoot && nodeV->isRoot) return false;

	double delta = cost(nodeUIndex, nodeVIndex) + cost(nodeXIndex, nodeYIndex) - cost(nodeUIndex, nodeXIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossNextU + crossNextV) : 0.) + armGain;

	if (!hasRootBounds && routeV->nbTerminals > 0
		&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
		return false;

	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;

	// Route U becomes its part up to U followed by the reversed part of route V up to V, and route V the
	// reversed part of route U after U followed by the part of route V after V
	const RouteEnds endsU = {oldU.first, nodeV->isRoot ? nodeUIndex : oldV.first, posU + posV};
	const int countV = (oldU.count - posU) + (oldV.count - posV);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{nodeX->isRoot ? nodeYIndex : oldU.last, nodeY->isRoot ? nodeXIndex : oldV.last, countV};
	delta += deltaFeedersAndGroups(endsU, endsV);

	// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
	if (delta - gain >= maxInterRoutePenaltyGain()) return false;
	delta += deltaInterRouteLoads(nodeU->cumulatedLoad + nodeV->cumulatedLoad,
		routeU->load + routeV->load - nodeU->cumulatedLoad - nodeV->cumulatedLoad);
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUIndex, nodeXIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUIndex, nodeVIndex); c.add(nodeXIndex, nodeYIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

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

	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move9()
{
	// With U and V both last in their routes, the routes would not change (as in move8)
	if (nodeX->isRoot && nodeY->isRoot) return false;

	double delta = cost(nodeUIndex, nodeYIndex) + cost(nodeVIndex, nodeXIndex) - cost(nodeUIndex, nodeXIndex) - cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? NULL : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossNextU + crossNextV) : 0.) + armGain;

	if (!hasRootBounds && routeV->nbTerminals > 0
		&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty)
		return false;

	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;

	// Route U becomes its part up to U followed by the part of route V after V, and route V its part up to
	// V followed by the part of route U after U
	const RouteEnds endsU = {oldU.first, nodeY->isRoot ? nodeUIndex : oldV.last, posU + (oldV.count - posV)};
	const int countV = posV + (oldU.count - posU);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{nodeV->isRoot ? nodeXIndex : oldV.first, nodeX->isRoot ? nodeVIndex : oldU.last, countV};
	delta += deltaFeedersAndGroups(endsU, endsV);

	// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
	if (delta - gain >= maxInterRoutePenaltyGain()) return false;
	delta += deltaInterRouteLoads(nodeU->cumulatedLoad + routeV->load - nodeV->cumulatedLoad,
		nodeV->cumulatedLoad + routeU->load - nodeU->cumulatedLoad);
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(nodeUIndex, nodeXIndex); c.remove(nodeVIndex, nodeYIndex);
		c.add(nodeUIndex, nodeYIndex); c.add(nodeVIndex, nodeXIndex);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? NULL : routeV);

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

	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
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
	const double armGain = ArmPriced ? armSlack(route, NULL) : 0.;
	const double gain = ((HasCrossings && currentCrossings > 0)
		? penalties.crossing * (edgeCrossCount(A->cour, X->cour) + edgeCrossCount(B->cour, Y->cour)) : 0.) + armGain;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(A->cour, X->cour); c.remove(B->cour, Y->cour);
		c.add(A->cour, B->cour); c.add(X->cour, Y->cour);
	})) return false;
	if (armGuard) armSnapshot(route, NULL);

	reverseSegment(X, B);
	routeU = route;
	intraRouteMove = true;
	return commitMove<HasCrossings>(change, delta);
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
	myBestSwapStar.moveCost = -moveEps;

	// Preprocessing insertion costs
	preprocessInsertions(routeU, routeV);
	preprocessInsertions(routeV, routeU);

	const ProblemData & data = params.d();
	const int nU = routeU->nbTerminals;
	const int nV = routeV->nbTerminals;
	const RootPair rURoot = routeU->rootIds;
	const RootPair rVRoot = routeV->rootIds;
	const RouteEnds endsU = endsOf(routeU);
	const RouteEnds endsV = endsOf(routeV);
	const ThreeBestInsert * bestInV = bestInsertTerminal[routeV->cour].data();
	const ThreeBestInsert * bestInU = bestInsertTerminal[routeU->cour].data();

	struct SwapNode
	{
		Node * node;
		Node * prev;
		int cour, prevCour, nextCour;
		bool isEnd;
		double inflow, deltaRemoval, costPrevNext, feederWithout;
		RouteEnds endsWithout;
		const ThreeBestInsert * bestInsertOther;
	};

	SwapNode stackU[64], stackV[64];
	std::vector<SwapNode> heapU, heapV;
	SwapNode * arrU = stackU;
	SwapNode * arrV = stackV;
	if (nU > 64) { heapU.resize(size_t(nU)); arrU = heapU.data(); }
	if (nV > 64) { heapV.resize(size_t(nV)); arrV = heapV.data(); }

	auto packRoute = [&](const Route * rt, const RouteEnds & ends, RootPair rtRoot, const ThreeBestInsert * bestOther, SwapNode * out) {
		int idx = 0;
		for (Node * nd = rt->root->next; !nd->isRoot; nd = nd->next)
		{
			SwapNode & s = out[idx++];
			s.node = nd;
			s.prev = nd->prev;
			s.cour = nd->cour;
			s.prevCour = nd->prev->cour;
			s.nextCour = nd->next->cour;
			s.inflow = data.inflow[s.cour];
			s.deltaRemoval = nd->deltaRemoval;
			s.costPrevNext = cost(s.prevCour, s.nextCour);
			s.isEnd = (nd->prev->isRoot || nd->next->isRoot);
			if (s.isEnd)
			{
				s.endsWithout = afterRemoval(ends, nd, nd, 1);
				s.feederWithout = feederCost(s.endsWithout, rtRoot);
			}
			s.bestInsertOther = &bestOther[s.cour];
		}
	};
	packRoute(routeU, endsU, rURoot, bestInV, arrU);
	packRoute(routeV, endsV, rVRoot, bestInU, arrV);

	// Evaluating the moves
	for (int i = 0; i < nU; i++)
	{
		const SwapNode & u = arrU[i];
		const double * rowU = costMatrix + size_t(u.cour) * size_t(stride);
		const double * rowUprev = costMatrix + size_t(u.prevCour) * size_t(stride);
		const double * rowUnext = costMatrix + size_t(u.nextCour) * size_t(stride);
		const ThreeBestInsert * insUinV = u.bestInsertOther;
		Node * const uLoc0 = insUinV->bestLocation[0];
		Node * const uLoc1 = insUinV->bestLocation[1];
		Node * const uLoc2 = insUinV->bestLocation[2];
		const double uCost0 = insUinV->bestCost[0];
		const double uCost1 = insUinV->bestCost[1];
		const double uCost2 = insUinV->bestCost[2];

		for (int j = 0; j < nV; j++)
		{
			const SwapNode & v = arrV[j];
			const double deltaPen = (u.inflow == v.inflow) ? 0.
				: deltaInterRouteLoads(routeU->load + v.inflow - u.inflow, routeV->load + u.inflow - v.inflow);

			// Quick filter: possibly early elimination of many SWAP* due to the load penalties and bounds on insertion costs
			const double base = deltaPen + u.deltaRemoval + v.deltaRemoval;
			if (base <= 0.)
			{
				// Evaluate best reinsertion cost of U in routeV where V has been removed
				Node * bestPosU = uLoc0;
				double extraV = uCost0;
				bool foundU = (bestPosU != v.node && bestPosU != v.prev);
				if (!foundU && uLoc1 != NULL)
				{
					bestPosU = uLoc1;
					extraV = uCost1;
					foundU = (bestPosU != v.node && bestPosU != v.prev);
					if (!foundU && uLoc2 != NULL)
					{
						bestPosU = uLoc2;
						extraV = uCost2;
						foundU = true;
					}
				}
				double costInPlaceU = rowU[v.prevCour] + rowU[v.nextCour] - v.costPrevNext;
				if (v.isEnd)
					costInPlaceU += feederCost(afterInsertion(v.endsWithout, v.prev, u.cour, u.cour, 1), rVRoot) - v.feederWithout;
				if (!foundU || costInPlaceU < extraV)
				{
					bestPosU = v.prev;
					extraV = costInPlaceU;
				}

				// Evaluate best reinsertion cost of V in routeU where U has been removed
				const ThreeBestInsert * insVinU = v.bestInsertOther;
				Node * bestPosV = insVinU->bestLocation[0];
				double extraU = insVinU->bestCost[0];
				bool foundV = (bestPosV != u.node && bestPosV != u.prev);
				if (!foundV && insVinU->bestLocation[1] != NULL)
				{
					bestPosV = insVinU->bestLocation[1];
					extraU = insVinU->bestCost[1];
					foundV = (bestPosV != u.node && bestPosV != u.prev);
					if (!foundV && insVinU->bestLocation[2] != NULL)
					{
						bestPosV = insVinU->bestLocation[2];
						extraU = insVinU->bestCost[2];
						foundV = true;
					}
				}
				double costInPlaceV = rowUprev[v.cour] + rowUnext[v.cour] - u.costPrevNext;
				if (u.isEnd)
					costInPlaceV += feederCost(afterInsertion(u.endsWithout, u.prev, v.cour, v.cour, 1), rURoot) - u.feederWithout;
				if (!foundV || costInPlaceV < extraU)
				{
					bestPosV = u.prev;
					extraU = costInPlaceV;
				}

				const double moveCost = base + extraU + extraV;
				if (moveCost < myBestSwapStar.moveCost)
				{
					myBestSwapStar.moveCost = moveCost;
					myBestSwapStar.U = u.node;
					myBestSwapStar.bestPositionU = bestPosU;
					myBestSwapStar.V = v.node;
					myBestSwapStar.bestPositionV = bestPosV;
				}
			}
		}
	}

	// Including RELOCATE from routeU towards routeV
	for (int i = 0; i < nU; i++)
	{
		const SwapNode & u = arrU[i];
		const double moveCost = u.deltaRemoval + u.bestInsertOther->bestCost[0]
			+ deltaInterRouteLoads(routeU->load - u.inflow, routeV->load + u.inflow);
		if (moveCost < myBestSwapStar.moveCost)
		{
			myBestSwapStar.moveCost = moveCost;
			myBestSwapStar.U = u.node;
			myBestSwapStar.bestPositionU = u.bestInsertOther->bestLocation[0];
			myBestSwapStar.V = NULL;
			myBestSwapStar.bestPositionV = NULL;
		}
	}

	// Including RELOCATE from routeV towards routeU
	for (int j = 0; j < nV; j++)
	{
		const SwapNode & v = arrV[j];
		const double moveCost = v.bestInsertOther->bestCost[0] + v.deltaRemoval
			+ deltaInterRouteLoads(routeU->load + v.inflow, routeV->load - v.inflow);
		if (moveCost < myBestSwapStar.moveCost)
		{
			myBestSwapStar.moveCost = moveCost;
			myBestSwapStar.U = NULL;
			myBestSwapStar.bestPositionU = NULL;
			myBestSwapStar.V = v.node;
			myBestSwapStar.bestPositionV = v.bestInsertOther->bestLocation[0];
		}
	}

	if (myBestSwapStar.U == NULL && myBestSwapStar.V == NULL) return false;

	// The evaluation above approximates the feeders when a move changes both an end of a route and its
	// neighbor, and ignores the crossings: the selected move is priced exactly before it is applied
	LinkChange change;
	const double delta = exactSwapStarCost(myBestSwapStar, change);
	if (delta > -moveEps) return false;

	// Applying the best move in case of improvement
	if (armGuard) armSnapshot(routeU, routeV);
	if (myBestSwapStar.bestPositionU != NULL) insertNode(myBestSwapStar.U, myBestSwapStar.bestPositionU);
	if (myBestSwapStar.bestPositionV != NULL) insertNode(myBestSwapStar.V, myBestSwapStar.bestPositionV);
	intraRouteMove = false;
	if (hasCrossings) return commitMove<true>(change, delta);
	return commitMove<false>(change, delta);
}

void LocalSearch::ensureDeltaRemoval(Route * R1)
{
	if (R1->whenLastDeltaRemoval >= R1->whenLastModified) return;
	const RouteEnds ends1 = endsOf(R1);
	const RootPair r1Root = R1->rootIds;
	const double r1Feeder = R1->feederCost;
	for (Node * U = R1->root->next; !U->isRoot; U = U->next)
	{
		const int p = U->prev->cour, u = U->cour, n = U->next->cour;
		double dr = cost(p, n) - cost(p, u) - cost(u, n);
		if (U->prev->isRoot || U->next->isRoot)
			dr += feederCost(afterRemoval(ends1, U, U, 1), r1Root) - r1Feeder;
		U->deltaRemoval = dr;
	}
	R1->whenLastDeltaRemoval = R1->whenLastModified;
}

void LocalSearch::preprocessInsertions(Route * R1, Route * R2)
{
	ensureDeltaRemoval(R1);
	auto & rowR2 = bestInsertTerminal[R2->cour];
	if (rowR2.empty()) rowR2.resize(params.nbTerminals + 1);

	const int r2Mod = R2->whenLastModified;
	bool anyStale = false;
	for (Node * U = R1->root->next; !U->isRoot; U = U->next)
	{
		if (r2Mod > rowR2[U->cour].whenLastCalculated) { anyStale = true; break; }
	}
	if (!anyStale) return;

	const int m = R2->nbTerminals;
	Node * stackPtr[65];
	int stackCur[65], stackNext[65];
	double stackEdge[65];
	std::vector<Node *> heapPtr;
	std::vector<int> heapCur, heapNext;
	std::vector<double> heapEdge;
	Node ** vPtr = stackPtr;
	int * vCur = stackCur;
	int * vNext = stackNext;
	double * vEdge = stackEdge;
	if (m >= 65)
	{
		heapPtr.resize(size_t(m + 1)); vPtr = heapPtr.data();
		heapCur.resize(size_t(m + 1)); vCur = heapCur.data();
		heapNext.resize(size_t(m + 1)); vNext = heapNext.data();
		heapEdge.resize(size_t(m + 1)); vEdge = heapEdge.data();
	}
	int k = 0;
	for (Node * V = R2->root; ; V = V->next)
	{
		vPtr[k] = V;
		vCur[k] = V->cour;
		vNext[k] = V->next->cour;
		if (k > 0 && k < m) vEdge[k] = cost(vCur[k], vNext[k]);
		if (V->next->isRoot) break;
		k++;
	}

	const RouteEnds ends2 = endsOf(R2);
	const RootPair r2Root = R2->rootIds;
	const double r2Feeder = R2->feederCost;
	constexpr double inf = std::numeric_limits<double>::infinity();

	for (Node * U = R1->root->next; !U->isRoot; U = U->next)
	{
		const int uIdx = U->cour;
		ThreeBestInsert & myBestInsert = rowR2[uIdx];
		if (r2Mod > myBestInsert.whenLastCalculated)
		{
			myBestInsert.whenLastCalculated = nbMoves;
			const double * rowU = costMatrix + size_t(uIdx) * size_t(stride);
			double b0 = inf, b1 = inf, b2 = inf;
			Node * l0 = NULL, * l1 = NULL, * l2 = NULL;

			auto add3 = [&](double c, Node * loc) {
				if (c >= b2) return;
				if (c >= b1) { b2 = c; l2 = loc; }
				else if (c >= b0) { b2 = b1; l2 = l1; b1 = c; l1 = loc; }
				else { b2 = b1; l2 = l1; b1 = b0; l1 = l0; b0 = c; l0 = loc; }
			};

			// k = 0: insert after R2->root (new first terminal)
			add3(rowU[vNext[0]] + feederCost({uIdx, ends2.last, ends2.count + 1}, r2Root) - r2Feeder, vPtr[0]);

			// k = 1 .. m - 1: interior positions (branchless, single costMatrix row)
			for (int p = 1; p < m; p++)
				add3(rowU[vCur[p]] + rowU[vNext[p]] - vEdge[p], vPtr[p]);

			// k = m: insert after last terminal (new last terminal)
			add3(rowU[vCur[m]] + feederCost({ends2.first, uIdx, ends2.count + 1}, r2Root) - r2Feeder, vPtr[m]);

			myBestInsert.bestCost[0] = b0; myBestInsert.bestLocation[0] = l0;
			myBestInsert.bestCost[1] = b1; myBestInsert.bestLocation[1] = l1;
			myBestInsert.bestCost[2] = b2; myBestInsert.bestLocation[2] = l2;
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
	myRoute->armOver = data.armCapacity ? armOverflow(myRoute) : 0.;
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
		if (!isNonEmpty)
		{
			lastEmptyCreatedMove = nbMoves;
			if (myRoute->cour < firstEmptyRoute) firstEmptyRoute = myRoute->cour;
		}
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

void LocalSearch::loadIndividual(const Individual & indiv)
{
	// Keep nbMoves monotonic across runs so routes[r].whenLastModified = nbMoves invalidates
	// cached SWAP* insertions in O(1) without clearing bestInsertTerminal.
	if (nbMoves > INT_MAX / 2)
	{
		nbMoves = 0;
		for (auto & row : bestInsertTerminal)
			for (auto & slot : row) slot.whenLastCalculated = -1;
		for (auto & rt : routes) rt.whenLastDeltaRemoval = -1;
	}
	nbMoves++;
	nbNonEmpty = 0;
	firstEmptyRoute = params.maxGroups;
	lastEmptyCreatedMove = nbMoves;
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
			myRoute->armOver = 0.;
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
				if (e >= 0) { currentCrossings += crossCount[e]; activateLink(e, 1, false); }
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
	repairRouteStamp.assign(params.maxGroups, 0);
	repairRoutes.reserve(params.maxGroups);
	repairNodes.reserve(params.nbTerminals);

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
		routes[i].whenLastDeltaRemoval = -1;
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
