// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#include "LocalSearch.h"
#include <algorithm>
#include <climits>
#include <iterator>
#include <format>
#include <stdexcept>

template < bool HasCrossings, bool ArmPriced >
void LocalSearch::runRISweep(const std::vector < int > & nodeList, bool tryEmpty, bool ignoreWhenLastModified)
{
	for (int uIdx : nodeList)
	{
		nodeU = &terminals[uIdx];
		const int lastTestRINodeU = nodeU->whenLastTestedRI;
		nodeU->whenLastTestedRI = nMoves;
		bool uLoaded = false;
		for (int vIdx : params.correlatedVertices[uIdx])
		{
			nodeV = &terminals[vIdx];
			if (ignoreWhenLastModified || std::max<int>(nodeU->route->whenLastModified, nodeV->route->whenLastModified) > lastTestRINodeU
				|| (riAcrossOrigins && nodeU->route->origin != nodeV->route->origin))
			{
				if (!uLoaded) { setLocalVariablesRouteU<HasCrossings>(); uLoaded = true; }
				setLocalVariablesRouteV<HasCrossings>();
				if (move1<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE
				if (relocatePair<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE (U,X) or (X,U)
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
					if (relocatePair<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // RELOCATE (U,X) or (X,U)
					if (!intraRouteMove && move8<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*
					if (!intraRouteMove && move9<HasCrossings, ArmPriced>()) { uLoaded = false; continue; } // 2-OPT*
				}
			}
		}

		/* MOVES INVOLVING AN EMPTY ROUTE -- NOT TESTED IN THE FIRST LOOP TO AVOID INCREASING TOO MUCH THE NUMBER OF GROUPS */
		if (tryEmpty)
		{
			const Route * rU = nodeU->route;
			if (!hasRootBounds && (rU->nTerminals <= 1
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
					for (int rIdx = 0; rIdx < nRoots && !applied; rIdx++)
					{
						routes[emptyIdx].rootIds = {rIdx, rIdx};
						if (move1<HasCrossings, ArmPriced>() || relocatePair<HasCrossings, ArmPriced>(false) || move9<HasCrossings, ArmPriced>()) applied = true;
					}
					if (applied) continue;
				}
				else
				{
					if (move1<HasCrossings, ArmPriced>()) continue; // RELOCATE
					if (relocatePair<HasCrossings, ArmPriced>(false)) continue; // RELOCATE (U,X) into an empty route, where (X,U) is the same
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
		if (routeU->nTerminals == 0) continue;
		const int lastTestSWAPStarRouteU = routeU->whenLastTestedSWAPStar;
		routeU->whenLastTestedSWAPStar = nMoves;
		nextStamp(adjacentStamp, adjacentMark);
		adjacentStamp[rU] = adjacentMark;
		adjacentRoutes.clear();
		for (const Node * u : terminalsOf(routeU))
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
			if (routeU->nTerminals > 0 && routeV->nTerminals > 0
				&& (ignoreWhenLastModified || std::max<int>(routeU->whenLastModified, routeV->whenLastModified)
					> lastTestSWAPStarRouteU || (swapStarAcrossOrigins && routeU->origin != routeV->origin)))
				swapStar();
		}
	}
}

void LocalSearch::run(Individual & indiv, const Penalties & penalties)
{
	ArmScope armScope(*this, data->armCapacity > 0, data->armCapacity > 0);
	this->penalties = penalties;
	updateMoveEps();
	hasCrossings = false;
	pricing.select(penalties);
	// The arm overflow is priced at penalties.load, which may be low enough to trade it for length: keep a
	// feasible individual if the search loses its feasibility
	std::unique_ptr<Individual> before;
	if (data->armCapacity && indiv.eval.isFeasible) before = std::make_unique<Individual>(indiv);
	loadIndividual(indiv);
	const bool firstLoopTestsAll = indiv.chromOrigin.empty();
	if (!firstLoopTestsAll) markOrigins(indiv.chromOrigin);

	// Shuffling the order of the nodes explored by the LS to allow for more diversity in the search, and
	// that of the neighbors of one terminal in 20 on average, so that these shuffles take linear time overall
	std::shuffle(orderNodes.begin(), orderNodes.end(), params.ran);
	for (int i = 1; i <= params.nTerminals; i++)
		if (params.ran() % 20 == 0)
			std::shuffle(params.correlatedVertices[i].begin(), params.correlatedVertices[i].end(), params.ran);

	runFullSearch(firstLoopTestsAll);

	// Register the solution produced by the LS in the individual
	exportIndividual(indiv);
	if (before && !indiv.eval.isFeasible) indiv = std::move(*before);
	indiv.chromOrigin.clear();
}

void LocalSearch::markOrigins(const std::vector < char > & origins)
{
	// loadIndividual stamped every route as modified at nMoves
	const int loaded = nMoves++;
	for (int i = 1; i <= params.nTerminals; i++) terminals[i].whenLastTestedRI = loaded;
	for (int r = 0; r < params.maxGroups; r++)
	{
		routes[r].origin = origins[r];
		routes[r].whenLastTestedSWAPStar = loaded;
		if (origins[r] == 0) routes[r].whenLastModified = nMoves;
	}
}

void LocalSearch::runFullSearch(bool firstLoopTestsAll)
{
	searchCompleted = false;
	bool swapStarTestsAll = firstLoopTestsAll;
	riAcrossOrigins = swapStarAcrossOrigins = !firstLoopTestsAll;
	for (loopID = 0; !searchCompleted; loopID++)
	{
		if (loopID >= 1) // Allows at least two loops since some moves involving empty routes are not checked at the first loop
			searchCompleted = true;
		const int improvementsBefore = nImprovements;

		/* CLASSICAL ROUTE IMPROVEMENT (RI) MOVES SUBJECT TO A PROXIMITY RESTRICTION */
		const bool testAll = loopID == 0 && firstLoopTestsAll;
		if (armPriced) runRISweep<false, true>(orderNodes, loopID > 0, testAll);
		else runRISweep<false>(orderNodes, loopID > 0, testAll);
		riAcrossOrigins = false;

		if (hasRootBounds)
		{
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nTerminals > 0)
					moveChangeRoot(&routes[r]);
		}

		// SWAP* once a sweep of the cheaper moves above improves nothing, as PyVRP applies its route operators:
		// before, its evaluations would go to routes that these moves are still changing. The later sweeps test
		// only the moves involving a route modified since they were last tested, so a sweep without improvement
		// leaves a local optimum of these moves.
		if (params.ap.useSwapStar && nImprovements == improvementsBefore)
		{
			/* (SWAP*) MOVES (Vidal 2022) FILTERED BY GRANULAR-NEIGHBOR ROUTE ADJACENCY (as in PyVRP, Wouda et al. 2024) */
			activeRoutes.clear();
			for (int r = 0; r < params.maxGroups; r++)
				if (routes[r].nTerminals > 0) activeRoutes.push_back(r);
			std::shuffle(activeRoutes.begin(), activeRoutes.end(), params.ran);
			runSwapStarSweep(activeRoutes, swapStarTestsAll);
			swapStarTestsAll = swapStarAcrossOrigins = false;
		}
	}
	riAcrossOrigins = swapStarAcrossOrigins = false;
}

int LocalSearch::nextStamp(std::vector < int > & stamps, int & mark)
{
	if (++mark == INT_MAX)
	{
		std::ranges::fill(stamps, 0);
		mark = 1;
	}
	return mark;
}

void LocalSearch::addNeighborRoutes(int nBase, int mark)
{
	for (int i = 0; i < nBase; i++)
	{
		const Route & rt = routes[repairRoutes[i]];
		for (const Node * u : terminalsOf(&rt))
		{
			for (int vIdx : params.correlatedVertices[u->cour])
			{
				const int rV = terminals[vIdx].route->cour;
				if (repairRouteStamp[rV] != mark && routes[rV].nTerminals > 0)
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
		for (const Node * u : terminalsOf(&routes[r]))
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
	pricing.select(penalties);

	loadIndividual(indiv);

	// Groups shortfall can be fixed by splitting any route, so run full LS directly
	if (nNonEmpty < data->groupsMin)
	{
		run(indiv, repairPenalties);
		return indiv.eval.isSearchFeasible;
	}

	auto isRouteViolated = [&](int r) -> bool {
		const Route & rt = routes[r];
		if (rt.nTerminals == 0) return false;
		if (rt.penalty > 0.) return true;
		// A root whose feeder links are out of bounds, or that may take more load than its capacity
		auto isRootViolated = [&](int r) {
			double load = rootLoads.fixedLoad[r];
			for (int s = 0; s < nRoots; s++) load += rootLoads.freeLoad[size_t(std::min(r, s)) * nRoots + std::max(r, s)];
			return load > data->rootCapacity[r] || rootLoads.feeders[r] < data->rootFeedersMin[r] || rootLoads.feeders[r] > data->rootFeedersMax[r];
		};
		if (hasRootBounds && rootPenaltyNow > 0. && (isRootViolated(rt.rootIds.first) || isRootViolated(rt.rootIds.last)))
			return true;
		// Check feeder link availability
		auto isAvailable = [&](int end, int root) { return data->isFeederAvailable[size_t(end) * size_t(nRoots) + size_t(root)] != 0; };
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

		// Check inter-terminal link availability
		for (const Node * u = rt.root->next; !u->next->isRoot; u = u->next)
			if (linkOf(u->cour, u->next->cour) == -1) return true;
		return false;
	};

	const int startMoves = nMoves;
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
				if (routes[r].nTerminals > 0)
					moveChangeRoot(&routes[r]);
		}
		if (params.ap.useSwapStar)
			runSwapStarSweep(repairRoutes, loopID == 0);
	}

	// Rare fallback: if any violation remains (e.g. multi-hop capacity cascade), run full-graph sweep
	bool stillViolated = (nNonEmpty < data->groupsMin);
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
	return indiv.eval.isSearchFeasible;
}

bool LocalSearch::repairCrossings(Individual & indiv)
{
	if (!data->hasCrossings || indiv.eval.nCrossings <= 0)
		return indiv.eval.isFeasible;

	this->penalties = params.crossingRepairPenalties();
	hasCrossings = true;
	pricing.select(penalties);
	ArmScope armScope(*this, data->armCapacity > 0, false);

	loadIndividual(indiv);

	const int startMoves = nMoves;
	for (int r = 0; r < params.maxGroups; r++)
		routes[r].whenLastTestedSWAPStar = startMoves;

	// Collect routes currently containing a crossing link (plus optional 1-hop granular neighbor routes)
	// and populate repairNodes with crossing-link endpoints first.
	auto collectCrossingScope = [&](bool includeNeighbors) {
		const int mark = nextStamp(repairRouteStamp, repairMark);
		repairRoutes.clear();
		for (int r = 0; r < params.maxGroups; r++)
		{
			if (routes[r].nTerminals < 2) continue;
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
		std::ranges::stable_partition(repairNodes, [&](int i) {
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
			const int movesBefore = nMoves;
			runRISweep<true>(repairNodes, loopID > 0, loopID == 0);
			if (hasRootBounds && currentCrossings > 0)
			{
				for (int r : repairRoutes)
					if (routes[r].nTerminals > 0)
						moveChangeRoot(&routes[r]);
			}

			if (nMoves != movesBefore && currentCrossings > 0)
			{
				// Refresh scope to include any newly modified / crossing routes
				collectCrossingScope(wide);
			}
		}
	}

	// Phase B: dirty-route crossing-guarded polish (only routes modified during Phase A and their neighbors)
	if (nMoves > startMoves)
	{
		const int mark = nextStamp(repairRouteStamp, repairMark);
		repairRoutes.clear();
		for (int r = 0; r < params.maxGroups; r++)
		{
			if (routes[r].nTerminals > 0 && routes[r].whenLastModified > startMoves)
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
					if (routes[r].nTerminals > 0 && routes[r].whenLastModified > startMoves)
						moveChangeRoot(&routes[r]);
			}
			if (params.ap.useSwapStar && currentCrossings == 0)
				runSwapStarSweep(repairRoutes, false);
		}
	}

	exportIndividual(indiv);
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

// Links of a change, as link indices, without the pairs that are not inter-terminal links and without the links that
// are both removed and added
template < std::invocable < int, int > LinkOf >
void resolveLinks(const LinkChange & change, LinkOf linkOf, int (&removed)[8], int & nRemoved, int (&added)[8], int & nAdded)
{
	nRemoved = 0;
	nAdded = 0;
	for (int k = 0; k < change.nRemoved; k++)
	{
		const int e = linkOf(change.removed[k][0], change.removed[k][1]);
		if (e >= 0) removed[nRemoved++] = e;
	}
	for (int k = 0; k < change.nAdded; k++)
	{
		const int e = linkOf(change.added[k][0], change.added[k][1]);
		if (e < 0) continue;
		bool isKept = false;
		for (int r = 0; r < nRemoved && !isKept; r++)
			if (removed[r] == e)
			{
				removed[r] = removed[--nRemoved];
				isKept = true;
			}
		if (!isKept) added[nAdded++] = e;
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
	int removed[8], added[8], nRemoved = 0, nAdded = 0;
	resolveLinks(change, [this](int a, int b) { return linkOf(a, b); }, removed, nRemoved, added, nAdded);
	auto isCrossing = [&](int e, int f) { return data.isCrossing(e, f); };
	int delta = 0;
	if (currentCrossings > 0)
	{
		for (int r = 0; r < nRemoved; r++)
		{
			const int er = removed[r];
			const int cr = crossCount[er];
			if (cr == 0) continue;
			delta -= cr;
			for (int s = r + 1; s < nRemoved; s++)
				if (crossCount[removed[s]] > 0 && isCrossing(er, removed[s])) delta++; // Counted once by each of the two
		}
	}
	for (int a = 0; a < nAdded; a++)
	{
		const int ea = added[a];
		if (!data.hasCrossing(ea)) continue;
		delta += crossCount[ea];
		if (crossCount[ea] > 0)
		{
			for (int r = 0; r < nRemoved; r++)
				if (isCrossing(ea, removed[r])) delta--;
		}
		for (int b = a + 1; b < nAdded; b++)
			if (isCrossing(ea, added[b])) delta++;
	}
	return delta;
}

void LocalSearch::activateLink(int e, int sign, bool markAffected)
{
	const ProblemData & data = params.d();
	data.forEachCrossing(e, [&](int f) {
		crossCount[f] += sign;
		if (markAffected)
		{
			terminals[data.linkU[f]].route->whenLastModified = nMoves;
			terminals[data.linkV[f]].route->whenLastModified = nMoves;
		}
	});
}

void LocalSearch::applyLinkChange(const LinkChange & change)
{
	if (!hasCrossings) return;
	int removed[8], added[8], nRemoved = 0, nAdded = 0;
	resolveLinks(change, [this](int a, int b) { return linkOf(a, b); }, removed, nRemoved, added, nAdded);
	for (int r = 0; r < nRemoved; r++) { activateLink(removed[r], -1); currentCrossings -= crossCount[removed[r]]; }
	for (int a = 0; a < nAdded; a++) { currentCrossings += crossCount[added[a]]; activateLink(added[a], 1); }
}

template < bool HasCrossings >
bool LocalSearch::commitMove(const LinkChange & change, double expectedDelta)
{
	nMoves++; // Increment move counter before updating route data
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
				throw std::logic_error(std::format("A reverted move left the cost changed by {:f}", actual - runningCost));
		}
#endif
		return false;
	}
	searchCompleted = false;
	nImprovements++;
	if constexpr (HasCrossings) applyLinkChange(change);
#ifdef HGS_CHECK_MOVES
	runningCost += expectedDelta;
	const double actual = penalizedCostFromScratch();
	if (std::fabs(actual - runningCost) > 1.e-6 * (1. + std::fabs(actual)))
	{
		throw std::logic_error(std::format("A move was priced at {:g} but changed the cost by {:g}", expectedDelta, actual - (runningCost - expectedDelta)));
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
	if (route->nTerminals == 0) return 0.;
	// The imbalance of the arms is unimodal along the route (see optimalRingSplit in Individual.cpp). With
	// integer inflows it has the parity of the load, so the larger arm and the overflow are whole numbers.
	const double load = route->load;
	double imbalance = load;
	for (const Node * u : terminalsOf(route))
	{
		const double difference = std::abs(2. * u->cumulatedLoad - load);
		if (difference > imbalance) break;
		imbalance = difference;
	}
	return std::max(0., (load + imbalance) / 2. - data->armCapacity);
}

void LocalSearch::armSnapshot(Route * rU, Route * rV)
{
	auto copySeq = [](const Route * r, std::vector < int > & seq) {
		seq.clear();
		for (const Node * u : terminalsOf(r)) seq.push_back(u->cour);
	};
	if (rV != nullptr && rV == rU) rV = nullptr; // rV, unlike rU, may be null
	armRouteU = rU;
	armRouteV = rV;
	copySeq(rU, armSequenceU);
	armModifiedU = rU->whenLastModified;
	armOverflowBefore = rU->armOver;
	if (rV)
	{
		copySeq(rV, armSequenceV);
		armModifiedV = rV->whenLastModified;
		armOverflowBefore += rV->armOver;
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

template < bool HasCrossings, bool ArmPriced, size_t N >
bool LocalSearch::tryMove(const std::array < SignedLink, N > & links, int crossingsRemoved, bool touchesRoot, auto && ends,
	auto && newLoads, auto && apply)
{
	// Summed as a fold rather than a loop, which GCC would also version for a unit stride of the cost matrix
	auto signedCost = [&](const SignedLink & link) { return link.sign > 0 ? cost(link.a, link.b) : -cost(link.a, link.b); };
	double delta = [&]<size_t... I>(std::index_sequence<I...>) {
		double sum = signedCost(links[0]);
		((sum += signedCost(links[I + 1])), ...);
		return sum;
	}(std::make_index_sequence<N - 1>{});
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? nullptr : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * crossingsRemoved : 0.) + armGain;

	// The ends of the routes change only if a node next to a sentinel of the root moves (see the class comment)
	if (touchesRoot)
	{
		if (!intraRouteMove && canPruneInterRouteFeeder(delta, gain)) return false;
		const auto [endsU, endsV] = ends();
		delta += deltaFeedersAndGroups(endsU, endsV);
	}

	if (!intraRouteMove)
	{
		// Early move pruning to save CPU time. Guarantees that this move cannot improve without checking additional (load...) constraints
		if (delta - gain >= maxInterRoutePenaltyGain()) return false;
		const auto [newLoadU, newLoadV] = newLoads();
		delta += deltaInterRouteLoads(newLoadU, newLoadV);
	}
	LinkChange change;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		for (const auto & [a, b, sign] : links)
			if (sign > 0) c.add(a, b);
			else c.remove(a, b);
	})) return false;
	if (armGuard) armSnapshot(routeU, intraRouteMove ? nullptr : routeV);
	apply();
	return commitMove<HasCrossings>(change, delta);
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move1()
{
	if (nodeUIndex == nodeYIndex) return false; // V precedes U: nothing changes
	return tryMove<HasCrossings, ArmPriced>(std::array {
			added(nodeUPrevIndex, nodeXIndex), removed(nodeUPrevIndex, nodeUIndex), removed(nodeUIndex, nodeXIndex),
			added(nodeVIndex, nodeUIndex), added(nodeUIndex, nodeYIndex), removed(nodeVIndex, nodeYIndex) },
		crossPrevU + crossNextU + crossNextV,
		nodeU->prev->isRoot || nodeX->isRoot || nodeV->isRoot || nodeY->isRoot,
		[&] {
			RouteEnds endsU = afterRemoval(endsOf(routeU), nodeU, nodeU, 1);
			RouteEnds endsV{};
			if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, nodeUIndex, nodeUIndex, 1);
			else endsV = afterInsertion(endsOf(routeV), nodeV, nodeUIndex, nodeUIndex, 1);
			return std::pair(endsU, endsV);
		},
		[&] { return std::pair(routeU->load - loadU, routeV->load + loadU); },
		[&] { insertNode(nodeU, nodeV); });
}


template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::relocatePair(bool tryReversed)
{
	if (nodeU == nodeY || nodeV == nodeX || nodeX->isRoot) return false;

	// The two orientations differ only in their two inserted links and the ends these give the routes
	const double removed = cost(nodeUPrevIndex, nodeXNextIndex) - cost(nodeUPrevIndex, nodeUIndex) - cost(nodeXIndex, nodeXNextIndex);
	const double removedVY = cost(nodeVIndex, nodeYIndex);
	const double armGain = ArmPriced ? armSlack(routeU, intraRouteMove ? nullptr : routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossPrevU + crossNextXU + crossNextV) : 0.) + armGain;
	const bool touchesRoot = nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->isRoot || nodeY->isRoot;
	const RouteEnds endsRemoved = touchesRoot ? afterRemoval(endsOf(routeU), nodeU, nodeX, 2) : RouteEnds();
	double loadDelta = 0.;
	bool hasLoadDelta = false;

	for (bool reversed : {false, true})
	{
		if (reversed && !tryReversed) break;
		const int firstIdx = reversed ? nodeXIndex : nodeUIndex;
		const int secondIdx = reversed ? nodeUIndex : nodeXIndex;
		double delta = removed + cost(nodeVIndex, firstIdx) + cost(secondIdx, nodeYIndex) - removedVY;

		if (touchesRoot)
		{
			if (!intraRouteMove && canPruneInterRouteFeeder(delta, gain)) continue;
			RouteEnds endsU = endsRemoved;
			RouteEnds endsV{};
			if (intraRouteMove) endsU = afterInsertion(endsU, nodeV, firstIdx, secondIdx, 2);
			else endsV = afterInsertion(endsOf(routeV), nodeV, firstIdx, secondIdx, 2);
			delta += deltaFeedersAndGroups(endsU, endsV);
		}

		if (!intraRouteMove)
		{
			if (delta - gain >= maxInterRoutePenaltyGain()) continue;
			if (!hasLoadDelta)
			{
				loadDelta = deltaInterRouteLoads(routeU->load - loadU - loadX, routeV->load + loadU + loadX);
				hasLoadDelta = true;
			}
			delta += loadDelta;
		}
		LinkChange change;
		if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
			c.remove(nodeUPrevIndex, nodeUIndex); c.remove(nodeXIndex, nodeXNextIndex); c.remove(nodeVIndex, nodeYIndex);
			c.add(nodeUPrevIndex, nodeXNextIndex); c.add(nodeVIndex, firstIdx); c.add(secondIdx, nodeYIndex);
		})) continue;
		if (armGuard) armSnapshot(routeU, intraRouteMove ? nullptr : routeV);

		Node * first = reversed ? nodeX : nodeU;
		Node * second = reversed ? nodeU : nodeX;
		insertNode(first, nodeV);
		insertNode(second, first);
		return commitMove<HasCrossings>(change, delta);
	}
	return false;
}

template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move4()
{
	if (nodeUIndex == nodeVPrevIndex || nodeUIndex == nodeYIndex) return false; // U and V are adjacent
	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeUIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeUIndex : ends.last;
		return ends;
	};
	return tryMove<HasCrossings, ArmPriced>(std::array {
			added(nodeUPrevIndex, nodeVIndex), added(nodeVIndex, nodeXIndex), removed(nodeUPrevIndex, nodeUIndex), removed(nodeUIndex, nodeXIndex),
			added(nodeVPrevIndex, nodeUIndex), added(nodeUIndex, nodeYIndex), removed(nodeVPrevIndex, nodeVIndex), removed(nodeVIndex, nodeYIndex) },
		crossPrevU + crossNextU + crossPrevV + crossNextV,
		nodeU->prev->isRoot || nodeX->isRoot || nodeV->prev->isRoot || nodeY->isRoot,
		[&] { return std::pair(swapped(endsOf(routeU)), swapped(endsOf(routeV))); },
		[&] { return std::pair(routeU->load + loadV - loadU, routeV->load + loadU - loadV); },
		[&] { swapNode(nodeU, nodeV); });
}


template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move5()
{
	if (nodeU == nodeV->prev || nodeX == nodeV->prev || nodeU == nodeY || nodeX->isRoot) return false;
	auto swapped = [&](RouteEnds ends, int dCount) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeVIndex : (ends.last == nodeVIndex) ? nodeXIndex : ends.last;
		ends.count += dCount;
		return ends;
	};
	return tryMove<HasCrossings, ArmPriced>(std::array {
			added(nodeUPrevIndex, nodeVIndex), added(nodeVIndex, nodeXNextIndex), removed(nodeUPrevIndex, nodeUIndex), removed(nodeXIndex, nodeXNextIndex),
			added(nodeVPrevIndex, nodeUIndex), added(nodeXIndex, nodeYIndex), removed(nodeVPrevIndex, nodeVIndex), removed(nodeVIndex, nodeYIndex) },
		crossPrevU + crossNextXU + crossPrevV + crossNextV,
		nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->isRoot,
		[&] {
			if (intraRouteMove) return std::pair(swapped(endsOf(routeU), 0), RouteEnds());
			return std::pair(swapped(endsOf(routeU), -1), swapped(endsOf(routeV), 1));
		},
		[&] { return std::pair(routeU->load + loadV - loadU - loadX, routeV->load + loadU + loadX - loadV); },
		[&] { swapNode(nodeU, nodeV); insertNode(nodeX, nodeU); });
}


template < bool HasCrossings, bool ArmPriced >
bool LocalSearch::move6()
{
	if (nodeX->isRoot || nodeY->isRoot || nodeY == nodeU->prev || nodeU == nodeY || nodeX == nodeV || nodeV == nodeX->next) return false;
	auto swapped = [&](RouteEnds ends) {
		ends.first = (ends.first == nodeUIndex) ? nodeVIndex : (ends.first == nodeVIndex) ? nodeUIndex : ends.first;
		ends.last = (ends.last == nodeXIndex) ? nodeYIndex : (ends.last == nodeYIndex) ? nodeXIndex : ends.last;
		return ends;
	};
	return tryMove<HasCrossings, ArmPriced>(std::array {
			added(nodeUPrevIndex, nodeVIndex), added(nodeYIndex, nodeXNextIndex), removed(nodeUPrevIndex, nodeUIndex), removed(nodeXIndex, nodeXNextIndex),
			added(nodeVPrevIndex, nodeUIndex), added(nodeXIndex, nodeYNextIndex), removed(nodeVPrevIndex, nodeVIndex), removed(nodeYIndex, nodeYNextIndex) },
		crossPrevU + crossNextXU + crossPrevV + crossNextYV,
		nodeU->prev->isRoot || nodeX->next->isRoot || nodeV->prev->isRoot || nodeY->next->isRoot,
		[&] { return std::pair(swapped(endsOf(routeU)), swapped(endsOf(routeV))); },
		[&] { return std::pair(routeU->load + loadV + loadY - loadU - loadX, routeV->load + loadU + loadX - loadV - loadY); },
		[&] { swapNode(nodeU, nodeV); swapNode(nodeX, nodeY); });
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
	const double armGain = ArmPriced ? armSlack(routeU, routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossNextU + crossNextV) : 0.) + armGain;

	if (canPruneInterRouteFeeder(delta, gain)) return false;

	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;

	// Route U becomes its part up to U followed by the reversed part of route V up to V, and route V the
	// reversed part of route U after U followed by the part of route V after V
	const RouteEnds endsU = {.first = oldU.first, .last = nodeV->isRoot ? nodeUIndex : oldV.first, .count = posU + posV};
	const int countV = (oldU.count - posU) + (oldV.count - posV);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{.first = nodeX->isRoot ? nodeYIndex : oldU.last, .last = nodeY->isRoot ? nodeXIndex : oldV.last, .count = countV};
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
	if (armGuard) armSnapshot(routeU, routeV);

	Node * rootU = routeU->root;
	Node * rootV = routeV->root;
	Node * rootUEnd = routeU->root->prev;
	Node * rootVEnd = routeV->root->prev;
	Node * rootVNext = rootV->next;

	Node * temp = nullptr;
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
	const double armGain = ArmPriced ? armSlack(routeU, routeV) : 0.;
	const double gain = (HasCrossings ? penalties.crossing * (crossNextU + crossNextV) : 0.) + armGain;

	if (canPruneInterRouteFeeder(delta, gain)) return false;

	const RouteEnds oldU = endsOf(routeU), oldV = endsOf(routeV);
	const int posU = nodeU->position, posV = nodeV->position;

	// Route U becomes its part up to U followed by the part of route V after V, and route V its part up to
	// V followed by the part of route U after U
	const RouteEnds endsU = {.first = oldU.first, .last = nodeY->isRoot ? nodeUIndex : oldV.last, .count = posU + (oldV.count - posV)};
	const int countV = posV + (oldU.count - posU);
	const RouteEnds endsV = (countV == 0) ? RouteEnds{0, 0, 0}
		: RouteEnds{.first = nodeV->isRoot ? nodeXIndex : oldV.first, .last = nodeX->isRoot ? nodeVIndex : oldU.last, .count = countV};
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
	if (armGuard) armSnapshot(routeU, routeV);

	Node * rootU = routeU->root;
	Node * rootV = routeV->root;
	Node * rootUEnd = rootU->prev;
	Node * rootVEnd = rootV->prev;
	Node * rootUPred = rootUEnd->prev;

	for (Node * node : nodesFrom(nodeY)) node->route = routeU;
	for (Node * node : nodesFrom(nodeX)) node->route = routeV;

	nodeU->next = nodeY;
	nodeY->prev = nodeU;
	nodeV->next = nodeX;
	nodeX->prev = nodeV;

	rootUEnd->prev = rootVEnd->prev;
	rootUEnd->prev->next = rootUEnd;
	rootVEnd->prev = nodeX->isRoot ? nodeV : rootUPred;
	rootVEnd->prev->next = rootVEnd;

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
	const double armGain = ArmPriced ? armSlack(route, nullptr) : 0.;
	const double gain = ((HasCrossings && currentCrossings > 0)
		? penalties.crossing * (edgeCrossCount(A->cour, X->cour) + edgeCrossCount(B->cour, Y->cour)) : 0.) + armGain;
	if (!finishEvaluation<HasCrossings>(delta, change, gain, armGain, [&](LinkChange & c) {
		c.remove(A->cour, X->cour); c.remove(B->cour, Y->cour);
		c.add(A->cour, B->cour); c.add(X->cour, Y->cour);
	})) return false;
	if (armGuard) armSnapshot(route, nullptr);

	reverseSegment(X, B);
	routeU = route;
	intraRouteMove = true;
	return commitMove<HasCrossings>(change, delta);
}

// Multi-depot route reassignment (Vidal et al., 2012, Operations Research 60(3):611-624): tests reassigning
// an entire route to other roots, under the per-root feeder link and capacity penalties: a radial subtree or a ring
// to each root, and, where rings may connect two roots, each end of a ring to each root.
bool LocalSearch::moveChangeRoot(Route * route)
{
	if (!hasRootBounds || route->nTerminals == 0) return false;
	const RootPair oldRoots = route->rootIds;
	const RouteEnds ends = endsOf(route);
	RootPair bestRoots = oldRoots;
	double bestDelta = -moveEps;
	for (int r = 0; r < nRoots; r++)
		for (int s = 0; s < nRoots; s++)
		{
			const RootPair roots = {.first = r, .last = s};
			if (roots == oldRoots || (s != r && !(isRinged && data->ringsBetweenRoots))) continue;
			const double delta = pricing.feederCostForRoots(ends, roots) - route->feederCost + rootPenaltyChange([&](int sign) {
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
	rootPenaltyNow = pricing.rootPenalty(rootLoads);
	route->rootIds = bestRoots;
	route->feederCost = pricing.feederCostForRoots(ends, bestRoots);
	nMoves++;
	nImprovements++;
	searchCompleted = false;
	route->whenLastModified = nMoves;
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
	const int nU = routeU->nTerminals;
	const int nV = routeV->nTerminals;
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
		for (Node * nd : terminalsOf(rt))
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
		const double * rowU = pricing.row(u.cour);
		const double * rowUprev = pricing.row(u.prevCour);
		const double * rowUnext = pricing.row(u.nextCour);
		const ThreeBestInsert * insUinV = u.bestInsertOther;

		for (int j = 0; j < nV; j++)
		{
			const SwapNode & v = arrV[j];
			const double deltaPen = (u.inflow == v.inflow) ? 0.
				: deltaInterRouteLoads(routeU->load + v.inflow - u.inflow, routeV->load + u.inflow - v.inflow);

			// Costs of reinserting in place: v where u was in route U, and u where v was in route V
			auto inPlaceCost = [&](const SwapNode & rem, double inPlaceLink, int inCour, RootPair targetRoot) -> double {
				double c = inPlaceLink - rem.costPrevNext;
				if (rem.isEnd)
					c += feederCost(afterInsertion(rem.endsWithout, rem.prev, inCour, inCour, 1), targetRoot) - rem.feederWithout;
				return c;
			};
			const double inPlaceU = inPlaceCost(u, rowUprev[v.cour] + rowUnext[v.cour], v.cour, rURoot);
			const double inPlaceV = inPlaceCost(v, rowU[v.prevCour] + rowU[v.nextCour], u.cour, rVRoot);

			// Quick filter: possibly early elimination of many SWAP* due to the load penalties and bounds on insertion costs.
			// A reinsertion in place may cost less than nothing: it takes back the link penalty of a removal that joins
			// two terminals without an inter-terminal link, or the penalty of a feeder link the removal makes the route use
			const double base = deltaPen + u.deltaRemoval + v.deltaRemoval;
			if (base + std::min(0., inPlaceU) + std::min(0., inPlaceV) <= 0.)
			{
				auto bestReinsert = [&](const ThreeBestInsert * ins, const SwapNode & rem, double costInPlace, Node * & outPos) -> double {
					Node * pos = ins->bestLocation[0];
					double best = ins->bestCost[0];
					bool found = (pos != rem.node && pos != rem.prev);
					if (!found && ins->bestLocation[1] != nullptr)
					{
						pos = ins->bestLocation[1];
						best = ins->bestCost[1];
						found = (pos != rem.node && pos != rem.prev);
						if (!found && ins->bestLocation[2] != nullptr)
						{
							pos = ins->bestLocation[2];
							best = ins->bestCost[2];
							found = true;
						}
					}
					if (!found || costInPlace < best) { pos = rem.prev; best = costInPlace; }
					outPos = pos;
					return best;
				};
				Node * bestPosU = nullptr;
				const double extraV = bestReinsert(insUinV, v, inPlaceV, bestPosU);
				Node * bestPosV = nullptr;
				const double extraU = bestReinsert(v.bestInsertOther, u, inPlaceU, bestPosV);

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

	// Including RELOCATE from routeU towards routeV, and from routeV towards routeU
	auto tryRelocate = [&](const SwapNode * arr, int n, bool fromU) {
		for (int i = 0; i < n; i++)
		{
			const SwapNode & s = arr[i];
			const double moveCost = s.deltaRemoval + s.bestInsertOther->bestCost[0]
				+ deltaInterRouteLoads(routeU->load + (fromU ? -s.inflow : s.inflow), routeV->load + (fromU ? s.inflow : -s.inflow));
			if (moveCost < myBestSwapStar.moveCost)
			{
				myBestSwapStar.moveCost = moveCost;
				myBestSwapStar.U = fromU ? s.node : nullptr;
				myBestSwapStar.bestPositionU = fromU ? s.bestInsertOther->bestLocation[0] : nullptr;
				myBestSwapStar.V = fromU ? nullptr : s.node;
				myBestSwapStar.bestPositionV = fromU ? nullptr : s.bestInsertOther->bestLocation[0];
			}
		}
	};
	tryRelocate(arrU, nU, true);
	tryRelocate(arrV, nV, false);

	if (myBestSwapStar.U == nullptr && myBestSwapStar.V == nullptr) return false;

	// The evaluation above approximates the feeder links when a move changes both an end of a route and its
	// neighbor, and ignores the crossings: the selected move is priced exactly before it is applied
	LinkChange change;
	const double delta = exactSwapStarCost(myBestSwapStar, change);
	if (delta > -moveEps) return false;

	// Applying the best move in case of improvement
	if (armGuard) armSnapshot(routeU, routeV);
	if (myBestSwapStar.bestPositionU != nullptr) insertNode(myBestSwapStar.U, myBestSwapStar.bestPositionU);
	if (myBestSwapStar.bestPositionV != nullptr) insertNode(myBestSwapStar.V, myBestSwapStar.bestPositionV);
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
	for (Node * U : terminalsOf(R1))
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
	if (rowR2.empty()) rowR2.resize(params.nTerminals + 1);

	const int r2Mod = R2->whenLastModified;
	bool anyStale = false;
	for (Node * U : terminalsOf(R1))
	{
		if (r2Mod > rowR2[U->cour].whenLastCalculated) { anyStale = true; break; }
	}
	if (!anyStale) return;

	const int m = R2->nTerminals;
	struct Slot { Node * ptr; int cur, next; double edge; };
	Slot stackSlots[65];
	std::vector<Slot> heapSlots;
	Slot * slots = stackSlots;
	if (m >= 65)
	{
		heapSlots.resize(size_t(m + 1));
		slots = heapSlots.data();
	}
	int k = 0;
	for (Node * V = R2->root; ; V = V->next)
	{
		const int c = V->cour, nx = V->next->cour;
		slots[k] = {V, c, nx, (k > 0 && k < m) ? cost(c, nx) : 0.};
		if (V->next->isRoot) break;
		k++;
	}

	const RouteEnds ends2 = endsOf(R2);
	const RootPair r2Root = R2->rootIds;
	const double r2Feeder = R2->feederCost;
	constexpr double inf = std::numeric_limits<double>::infinity();

	for (Node * U : terminalsOf(R1))
	{
		const int uIdx = U->cour;
		ThreeBestInsert & myBestInsert = rowR2[uIdx];
		if (r2Mod > myBestInsert.whenLastCalculated)
		{
			myBestInsert.whenLastCalculated = nMoves;
			const double * rowU = pricing.row(uIdx);
			double b0 = inf, b1 = inf, b2 = inf;
			Node * l0 = nullptr, * l1 = nullptr, * l2 = nullptr;

			auto add3 = [&](double c, Node * loc) {
				if (c >= b2) return;
				if (c >= b1) { b2 = c; l2 = loc; }
				else if (c >= b0) { b2 = b1; l2 = l1; b1 = c; l1 = loc; }
				else { b2 = b1; l2 = l1; b1 = b0; l1 = l0; b0 = c; l0 = loc; }
			};

			// k = 0: insert after R2->root (new first terminal)
			add3(rowU[slots[0].next] + feederCost({.first = uIdx, .last = ends2.last, .count = ends2.count + 1}, r2Root) - r2Feeder, slots[0].ptr);

			// k = 1 .. m - 1: interior positions (branchless, single costMatrix row)
			for (int p = 1; p < m; p++)
				add3(rowU[slots[p].cur] + rowU[slots[p].next] - slots[p].edge, slots[p].ptr);

			// k = m: insert after last terminal (new last terminal); m, a number of terminals, is never negative
			add3(rowU[slots[m].cur] + feederCost({.first = ends2.first, .last = uIdx, .count = ends2.count + 1}, r2Root) - r2Feeder, slots[m].ptr); // NOLINT(clang-analyzer-security.ArrayBound)

			myBestInsert.bestCost[0] = b0; myBestInsert.bestLocation[0] = l0;
			myBestInsert.bestCost[1] = b1; myBestInsert.bestLocation[1] = l1;
			myBestInsert.bestCost[2] = b2; myBestInsert.bestLocation[2] = l2;
		}
	}
}

double LocalSearch::sequenceCost(const std::vector < int > & sequence, RootPair roots, double * outLoad) const
{
	if (sequence.empty()) { if (outLoad) *outLoad = 0.; return 0.; }
	double linkCost = 0.;
	double load = data->inflow[sequence[0]];
	for (size_t k = 1; k < sequence.size(); k++)
	{
		const int a = sequence[k - 1], b = sequence[k];
		linkCost += cost(a, b);
		load += data->inflow[b];
	}
	if (outLoad) *outLoad = load;
	return linkCost + feederCost({.first = sequence.front(), .last = sequence.back(), .count = (int)sequence.size()}, roots) + pricing.loadPenalty(load);
}

double LocalSearch::exactSwapStarCost(const SwapStarElement & move, LinkChange & change)
{
	// The two routes after the move: U (if moved) goes after bestPositionU in route V, and V (if moved)
	// after bestPositionV in route U
	auto rebuild = [](const Route * route, const Node * removed, const Node * inserted, const Node * position) {
		std::vector < int > sequence;
		if (inserted != nullptr && position == route->root) sequence.push_back(inserted->cour);
		for (const Node * node : terminalsOf(route))
		{
			if (node != removed) sequence.push_back(node->cour);
			if (inserted != nullptr && node == position) sequence.push_back(inserted->cour);
		}
		return sequence;
	};
	auto current = [](const Route * route) {
		std::vector < int > sequence;
		for (const Node * node : terminalsOf(route)) sequence.push_back(node->cour);
		return sequence;
	};
	const std::vector < int > newU = rebuild(routeU, move.U, move.V, move.bestPositionV);
	const std::vector < int > newV = rebuild(routeV, move.V, move.U, move.bestPositionU);

	double loadNewU = 0., loadNewV = 0.;
	double delta = sequenceCost(newU, routeU->rootIds, &loadNewU) + sequenceCost(newV, routeV->rootIds, &loadNewV)
		- (routeU->linkCost + routeU->feederCost + routeU->penalty)
		- (routeV->linkCost + routeV->feederCost + routeV->penalty);
	if (data->groupsMin > 0)
	{
		const int after = nNonEmpty - (int)newU.empty() - (int)newV.empty();
		delta += pricing.groupsPenalty(after) - pricing.groupsPenalty(nNonEmpty);
	}
	if (hasRootBounds) delta += deltaRootLoads(loadNewU, loadNewV);

	// Links removed and added, as the differences between the pairs of consecutive terminals
	if (hasCrossings)
	{
		auto pairs = [](const std::vector < int > & a, const std::vector < int > & b) {
			std::vector < std::pair < int, int > > result;
			for (const std::vector < int > * sequence : {&a, &b})
				for (size_t k = 1; k < sequence->size(); k++)
				{
					const int p = (*sequence)[k - 1], q = (*sequence)[k];
					result.emplace_back(std::min(p, q), std::max(p, q));
				}
			std::ranges::sort(result);
			return result;
		};
		const auto before = pairs(current(routeU), current(routeV));
		const auto after = pairs(newU, newV);
		std::vector < std::pair < int, int > > removed, added;
		std::ranges::set_difference(before, after, std::back_inserter(removed));
		std::ranges::set_difference(after, before, std::back_inserter(added));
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
	const bool wasNonEmpty = (myRoute->nTerminals > 0);
	const double oldLoad = wasNonEmpty ? myRoute->load : 0.;
	int myplace = 0;
	double myload = 0.;
	double mylinkCost = 0.;

	Node * mynode = myRoute->root;
	mynode->position = 0;
	mynode->cumulatedLoad = 0.;

	do
	{
		mynode = mynode->next;
		myplace++;
		mynode->position = myplace;
		mylinkCost += cost(mynode->prev->cour, mynode->cour);
		if (!mynode->isRoot) myload += data->inflow[mynode->cour];
		mynode->cumulatedLoad = myload;
	} while (!mynode->isRoot);

	myRoute->load = myload;
	myRoute->linkCost = mylinkCost;
	myRoute->penalty = pricing.loadPenalty(myload);
	myRoute->nTerminals = myplace - 1;
	myRoute->first = myRoute->root->next->cour;
	myRoute->last = myRoute->root->prev->prev->cour;
	myRoute->feederCost = feederCost(endsOf(myRoute), myRoute->rootIds);
	myRoute->armOver = data->armCapacity ? armOverflow(myRoute) : 0.;
	// Remember "when" this route has been last modified (will be used to filter unnecessary move evaluations)
	myRoute->whenLastModified = nMoves;

	const bool isNonEmpty = (myRoute->nTerminals > 0);
	if (hasRootBounds)
	{
		addRoute(myRoute, oldLoad, -1);
		addRoute(myRoute, myload, 1);
		rootPenaltyNow = pricing.rootPenalty(rootLoads);
	}
	if (wasNonEmpty != isNonEmpty)
	{
		nNonEmpty += isNonEmpty ? 1 : -1;
		if (!isNonEmpty)
		{
			lastEmptyCreatedMove = nMoves;
			firstEmptyRoute = std::min(myRoute->cour, firstEmptyRoute);
		}
	}
}

#ifdef HGS_CHECK_MOVES
double LocalSearch::penalizedCostFromScratch() const
{
	const ProblemData & data = params.d();
	double total = 0.;
	int nNonEmpty = 0;
	std::vector < int > next(params.nTerminals + 1, 0);
	RootLoads loads;
	if (hasRootBounds) loads.reset(nRoots);
	for (const Route & route : routes)
	{
		std::vector < int > sequence;
		double ld = 0.;
		for (const Node * node : terminalsOf(&route))
		{
			if (!sequence.empty()) next[sequence.back()] = node->cour;
			sequence.push_back(node->cour);
			ld += data.inflow[node->cour];
		}
		if (sequence.empty()) continue;
		next[sequence.back()] = 0;
		nNonEmpty++;
		total += sequenceCost(sequence, route.rootIds);
		if (hasRootBounds) loads.add(data, route.rootIds, ld, 1);
	}
	total += pricing.groupsPenalty(nNonEmpty);
	if (hasRootBounds) total += penalties.groups * loads.feederViolation(data) + penalties.load * loads.overflow(data);
	if (!hasCrossings) return total;
	int crossingEnds = 0;
	for (int i = 1; i <= params.nTerminals; i++)
	{
		const int e = (next[i] == 0) ? -1 : linkOf(i, next[i]);
		if (e < 0) continue;
		data.forEachCrossing(e, [&](int f) {
			if (next[data.linkU[f]] == data.linkV[f] || next[data.linkV[f]] == data.linkU[f]) crossingEnds++;
		});
	}
	if (currentCrossings != crossingEnds / 2)
		throw std::logic_error(std::format("Incremental crossing count drifted: tracked {}, actual {}", currentCrossings, crossingEnds / 2));
	return total + penalties.crossing * (crossingEnds / 2);
}
#endif

void LocalSearch::loadIndividual(const Individual & indiv)
{
	// Keep nMoves monotonic across runs so routes[r].whenLastModified = nMoves invalidates
	// cached SWAP* insertions in O(1) without clearing bestInsertTerminal.
	if (nMoves > INT_MAX / 2)
	{
		nMoves = 0;
		for (auto & row : bestInsertTerminal)
			for (auto & slot : row) slot.whenLastCalculated = -1;
		for (auto & rt : routes) rt.whenLastDeltaRemoval = -1;
	}
	nMoves++;
	nNonEmpty = 0;
	firstEmptyRoute = params.maxGroups;
	lastEmptyCreatedMove = nMoves;
	if (hasRootBounds) rootLoads.reset(nRoots);
	for (int r = 0; r < params.maxGroups; r++)
	{
		Node * myRoot = &roots[r];
		Node * myRootEnd = &rootsEnd[r];
		Route * myRoute = &routes[r];
		myRoot->prev = myRootEnd;
		myRootEnd->next = myRoot;
		myRoute->rootIds = hasRootBounds ? indiv.chromRoot[r] : RootPair();
		myRoute->origin = 0;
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
			myRoute->nTerminals = 0;
			updateRouteData(myRoute);
		}
		else
		{
			myRoot->next = myRootEnd;
			myRootEnd->prev = myRoot;
			myRoute->nTerminals = 0;
			updateRouteData(myRoute);
			firstEmptyRoute = std::min(r, firstEmptyRoute);
		}
	}

	if (hasRootBounds) rootPenaltyNow = pricing.rootPenalty(rootLoads);

	// Crossing state of the links of the solution
	currentCrossings = 0;
	if (hasCrossings)
	{
		std::ranges::fill(crossCount, 0);
		for (const std::vector < int > & group : indiv.chromR)
			for (size_t k = 1; k < group.size(); k++)
			{
				const int a = group[k - 1], b = group[k];
				const int e = linkOf(a, b);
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
		if (routes[r].nTerminals == 0) continue;
		indiv.chromR[out].clear();
		for (const Node * node : nodesFrom(roots[r].next))
			indiv.chromR[out].push_back(node->cour);
		if (hasRootBounds) indiv.chromRoot[out] = routes[r].rootIds;
		out++;
	}
	for (int r = out; r < params.maxGroups; r++)
		indiv.chromR[r].clear();

	indiv.evaluateCompleteCost(params, hasCrossings ? currentCrossings : EvalIndiv::UNKNOWN_CROSSINGS);
}

LocalSearch::LocalSearch(Params & params)
	: params(params),
	  terminals(size_t(params.nTerminals + 1)),
	  roots(size_t(params.maxGroups)),
	  rootsEnd(size_t(params.maxGroups)),
	  routes(size_t(params.maxGroups)),
	  bestInsertTerminal(size_t(params.maxGroups)),
	  data(params.data.get()),
	  pricing(*params.data)
{
	if (data->hasCrossings) crossCount.assign(data->linkU.size(), 0);
	hasCrossings = data->hasCrossings;
	isRinged = (data->topology == Topology::Ringed);
	nRoots = data->nRoots;
	hasRootBounds = data->hasRootBounds;
	if (hasRootBounds) rootLoads.reset(nRoots);
	activeRoutes.reserve(params.maxGroups);
	adjacentStamp.assign(params.maxGroups, 0);
	adjacentRoutes.reserve(params.maxGroups);
	repairRouteStamp.assign(params.maxGroups, 0);
	repairRoutes.reserve(params.maxGroups);
	repairNodes.reserve(params.nTerminals);

	for (int i = 0; i <= params.nTerminals; i++)
	{
		terminals[i].cour = i;
		terminals[i].isRoot = false;
		terminals[i].whenLastTestedRI = -1;
	}
	for (int i = 0; i < params.maxGroups; i++)
	{
		routes[i].cour = i;
		routes[i].nTerminals = 0;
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
	for (int i = 1 ; i <= params.nTerminals ; i++) orderNodes.push_back(i);
}
