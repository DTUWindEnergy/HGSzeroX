// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#ifndef LOCALSEARCH_H
#define LOCALSEARCH_H

#include "Pricing.h"

#include <iterator>
#include <ranges>

struct Node ;

// Structure containing a route (the sequence of a group, between two sentinels of the root)
struct Route
{
	int cour = 0;							// Route index
	RootPair rootIds;					// Explicit roots (used when hasRootBounds)
	int nTerminals = 0;					// Number of terminals in the route
	int first = 0;							// First terminal (0 if empty)
	int last = 0;							// Last terminal (0 if empty)
	int whenLastModified = 0;				// "When" this route has been last modified
	int whenLastTestedSWAPStar = 0;			// "When" the SWAP* moves for this route have been last tested
	int whenLastDeltaRemoval = 0;			// "When" deltaRemoval of nodes in this route was last computed
	Node * root = nullptr;						// Sentinel of the root at the start of the route (root->prev is the sentinel at its end)
	double load = 0.;						// Total load of the route
	double linkCost = 0.;					// Sum of the penalized costs of the inter-terminal links
	double feederCost = 0.;					// Penalized cost of the feeder links (see Pricing::feederCost)
	double penalty = 0.;						// Current load penalty
	double armOver = 0.;				// Load of the larger arm of the optimal split of the ring above armCapacity (see LocalSearch::armOverflow)
	char origin = 0;					// Parent that the loaded solution copied the route from unchanged, or 0 (see LocalSearch::markOrigins)
};

struct Node
{
	bool isRoot = false;						// Tells whether this node is a sentinel of the root
	int cour = 0;							// Node index (0 for the root)
	int position = 0;						// Position in the route (0 for the sentinel at its start)
	int whenLastTestedRI = 0;				// "When" the RI moves for this node have been last tested
	Node * next = nullptr;						// Next node in the route order
	Node * prev = nullptr;						// Previous node in the route order
	Route * route = nullptr;						// Pointer towards the associated route
	double cumulatedLoad = 0.;				// Cumulated load on this route until the terminal (including itself)
	double deltaRemoval = 0.;				// Difference of cost in the current route if the node is removed (used in SWAP*)
};

// Iterates over the nodes of a route up to the sentinel at its end, which it excludes
struct RouteNodeIterator
{
	using value_type = Node *;
	using difference_type = std::ptrdiff_t;
	Node * node = nullptr;
	Node * operator*() const { return node; }
	RouteNodeIterator & operator++() { node = node->next; return *this; }
	RouteNodeIterator operator++(int) { RouteNodeIterator previous = *this; node = node->next; return previous; }
	bool operator==(std::default_sentinel_t /*unused*/) const { return node->isRoot; }
};

// The nodes from first to the end of its route, as a range of Node *. A loop over it must not relink the
// nodes it visits.
inline std::ranges::subrange < RouteNodeIterator, std::default_sentinel_t > nodesFrom(Node * first)
{
	return {RouteNodeIterator{first}, std::default_sentinel};
}

// The terminals of a route, in route order
inline auto terminalsOf(const Route * route) { return nodesFrom(route->root->next); }

// Inter-terminal links that a move removes and adds, as pairs of node indices (pairs involving the root are ignored)
// Built for every move evaluated and read only up to nRemoved and nAdded, so its arrays are left uninitialized.
// NOLINTNEXTLINE(cppcoreguidelines-pro-type-member-init)
struct LinkChange
{
	int removed[8][2];
	int added[8][2];
	int nRemoved = 0;
	int nAdded = 0;
	void remove(int a, int b) { removed[nRemoved][0] = a; removed[nRemoved][1] = b; nRemoved++; }
	void add(int a, int b) { added[nAdded][0] = a; added[nAdded][1] = b; nAdded++; }
};

// Structure used in SWAP* to remember the three best insertion positions of a terminal in a given route
struct ThreeBestInsert
{
	int whenLastCalculated = -1;
	double bestCost[3] = {};
	Node * bestLocation[3] = {};
};

// Structured used to keep track of the best SWAP* move
struct SwapStarElement
{
	double moveCost = std::numeric_limits<double>::infinity();
	Node * U = nullptr ;
	Node * bestPositionU = nullptr;
	Node * V = nullptr;
	Node * bestPositionV = nullptr;
};

// Main local search structure.
//
// The penalized cost of a solution is the sum over its routes of the costs of their inter-terminal links,
// feeder links and load penalties, plus the penalties of the groups missing below groupsMin and of the crossings. The
// root carries no cost in the link sums (see Pricing::cost), so the classical move evaluations of
// HGS price the inter-terminal links of a move, and the feeder links are priced separately from the ends of the routes
// that the move produces.
//
// Each move is evaluated in the same order:
// - the change of the inter-terminal link costs, with the classical HGS formulas;
// - the change of the feeder link costs and of the penalty of the missing groups, from the ends and sizes
//   of the routes after the move (afterRemoval, afterInsertion, or the explicit ends of the 2-opt*
//   moves). Feeder link costs depend only on the first and last terminals of a route and on whether it is
//   empty (or, for a ring, its count), so moves 1 to 6 skip this step unless a node they move or
//   relink is next to a sentinel of the root;
// - early pruning against the load penalties of the routes, allowing for the largest gain the
//   crossings and the arm overflows could bring;
// - the change of the load penalties, then that of the crossings (finishEvaluation);
// - on rings with non-unit inflows, the change of the arm overflows, once the move is applied (commitMove,
//   see armGuard).
//
// Crossings are priced only in the runs whose crossing penalty is positive. The genetic search runs
// with no crossing penalty (see Population::repairCrossings); repairCrossings raises it to remove the
// crossings of an individual. The crossing state (crossCount) and the link
// changes of the moves are kept only in the runs that price crossings (hasCrossings).
class LocalSearch
{

private:

	Params & params ;							// Problem parameters
	Penalties penalties;						// Penalty weights of the current run
	bool searchCompleted = false;						// Tells whether all moves have been evaluated without success
	int nMoves = 0;								// Total number of moves (RI and SWAP*) applied during the local search. Attention: this is not only a simple counter, it is also used to avoid repeating move evaluations
	int nImprovements = 0;						// Moves that took effect: unlike nMoves, not those that the arm guard undid (see commitMove)
	std::vector < int > orderNodes;				// Randomized order for checking the nodes in the RI local search
	std::vector < int > activeRoutes;			// Non-empty route indices (reused in SWAP* and shuffled per loop)
	std::vector < int > adjacentStamp;			// Timestamp per route for granular-neighbor adjacency in SWAP*
	std::vector < int > adjacentRoutes;			// Scratch list of routes adjacent to routeU in SWAP*
	int adjacentMark = 0;						// Monotonic stamp for adjacentStamp
	std::vector < int > repairRouteStamp;		// Timestamp per route for scoped repair / SWAP*
	std::vector < int > repairRoutes;			// Scratch list of routes active in scoped repair
	std::vector < int > repairNodes;			// Scratch list of terminals active in scoped repair
	int repairMark = 0;							// Monotonic stamp for repairRouteStamp
	int nNonEmpty = 0;							// Number of non-empty routes
	int firstEmptyRoute = 0;					// Lower bound on the smallest index of an empty route
	int lastEmptyCreatedMove = 0;				// nMoves when a route last became empty
	int loopID = 0;									// Current loop index

	/* THE SOLUTION IS REPRESENTED AS A LINKED LIST OF ELEMENTS */
	std::vector < Node > terminals;				// Elements representing terminals (terminals[0] is a sentinel and should not be accessed)
	std::vector < Node > roots;					// Sentinels of the root at the start of each route
	std::vector < Node > rootsEnd;				// Sentinels of the root at the end of each route
	std::vector < Route > routes;				// Elements representing routes
	std::vector < std::vector < ThreeBestInsert > > bestInsertTerminal;   // (SWAP*) For each route and node, storing the cheapest insertion cost

	/* CROSSINGS OF THE CURRENT SOLUTION */
	std::vector < int > crossCount;				// [e] Number of links in the solution that cross link e
	int currentCrossings = 0;					// Number of crossing pairs in the current solution (maintained when hasCrossings)
	bool hasCrossings;							// Whether the current run penalizes crossings and any two links of the problem cross (otherwise the crossing state is not kept)

	/* TEMPORARY VARIABLES USED IN THE LOCAL SEARCH LOOPS */
	// nodeUPrev -> nodeU -> nodeX -> nodeXNext
	// nodeVPrev -> nodeV -> nodeY -> nodeYNext
	Node * nodeU = nullptr;
	Node * nodeX = nullptr;
	Node * nodeV = nullptr;
	Node * nodeY = nullptr;
	Route * routeU = nullptr;
	Route * routeV = nullptr;
	int nodeUPrevIndex = 0, nodeUIndex = 0, nodeXIndex = 0, nodeXNextIndex = 0;
	int nodeVPrevIndex = 0, nodeVIndex = 0, nodeYIndex = 0, nodeYNextIndex = 0;
	double loadU = 0., loadX = 0., loadV = 0., loadY = 0.;
	int crossPrevU = 0, crossNextU = 0, crossNextXU = 0;
	int crossPrevV = 0, crossNextV = 0, crossNextYV = 0;
	bool intraRouteMove = false;

	template < bool HasCrossings >
	void setLocalVariablesRouteU(); // Initializes some local variables and distances associated to routeU to avoid always querying the same values in the distance matrix
	template < bool HasCrossings >
	void setLocalVariablesRouteV(); // Initializes some local variables and distances associated to routeV to avoid always querying the same values in the distance matrix

	/* COST COMPONENTS */
	double cost(int i, int j) const { return pricing.cost(i, j); }
	const ProblemData * data;					// Problem data (shorthand for params.d())
	bool isRinged;
	int nRoots = 1;
	bool hasRootBounds = false;
	RootLoads rootLoads;						// Feeder links and loads of the roots of the routes (when hasRootBounds)
	double rootPenaltyNow = 0.;					// Root penalties of rootLoads (when hasRootBounds)
	double moveEps = 0.;						// Scale-relative improvement tolerance for the active penalties
	void updateMoveEps()
	{
		const double maxPen = std::max({penalties.load * data->maxInflow, penalties.groups, penalties.link, penalties.crossing});
		moveEps = std::max(data->lengthEps, 1.e-9 * maxPen);
	}
	// Change of the root penalties if apply(1) changes rootLoads (apply(-1) undoing it)
	double rootPenaltyChange(std::invocable < int > auto && apply) { return pricing.rootPenaltyChange(rootLoads, rootPenaltyNow, apply); }
	// Adds sign times the feeder links and load of a route at its roots, with the given load (none if empty)
	void addRoute(const Route * route, double load, int sign) { if (load > 0.) rootLoads.add(*data, route->rootIds, load, sign); }
	double maxInterRoutePenaltyGain() const
	{
		return routeU->penalty + routeV->penalty + (hasRootBounds ? rootPenaltyNow : 0.);
	}
	// Change of the root penalties when routeU and routeV take the given loads (0 when empty)
	double deltaRootLoads(double newLoadU, double newLoadV)
	{
		return rootPenaltyChange([&](int sign) {
			addRoute(routeU, routeU->load, -sign);
			addRoute(routeV, routeV->load, -sign);
			addRoute(routeU, newLoadU, sign);
			addRoute(routeV, newLoadV, sign);
		});
	}
	double deltaInterRouteLoads(double newLoadU, double newLoadV)
	{
		double delta = pricing.loadPenalty(newLoadU) - routeU->penalty + pricing.loadPenalty(newLoadV) - routeV->penalty;
		if (hasRootBounds) delta += deltaRootLoads(newLoadU, newLoadV);
		return delta;
	}
	bool canPruneInterRouteFeeder(double delta, double gain) const
	{
		return !hasRootBounds && routeV->nTerminals > 0
			&& delta - gain >= routeU->feederCost + routeV->feederCost + routeU->penalty + routeV->penalty;
	}
	double feederCost(const RouteEnds & ends, RootPair roots) const { return pricing.feederCost(ends, roots); }
	int findFirstEmptyRoute()
	{
		if (nNonEmpty >= params.maxGroups) return -1;
		while (routes[firstEmptyRoute].nTerminals > 0) firstEmptyRoute++;
		return firstEmptyRoute;
	}
	static RouteEnds endsOf(const Route * route) { return {.first = route->first, .last = route->last, .count = route->nTerminals}; }

	// Ends of a route after the removal of its consecutive nodes a to b (k terminals)
	static RouteEnds afterRemoval(RouteEnds ends, const Node * a, const Node * b, int k)
	{
		ends.count -= k;
		if (ends.count == 0) return {0, 0, 0};
		if (a->prev->isRoot) ends.first = b->next->cour;
		if (b->next->isRoot) ends.last = a->prev->cour;
		return ends;
	}

	// Ends of a route (given after any removal) after the insertion of k terminals, the sequence p to q, after node V
	static RouteEnds afterInsertion(RouteEnds ends, const Node * V, int p, int q, int k)
	{
		if (ends.count == 0) return {p, q, k};
		if (V->isRoot) ends.first = p;
		else if (V->cour == ends.last) ends.last = q;
		ends.count += k;
		return ends;
	}

	// Change of the feeder link costs and of the penalty of the missing groups when routeU and routeV take the
	// given ends (a single route when intraRouteMove); the root penalties are those of deltaInterRouteLoads
	double deltaFeedersAndGroups(const RouteEnds & endsU, const RouteEnds & endsV) const
	{
		double delta = (endsU != endsOf(routeU)) ? (feederCost(endsU, routeU->rootIds) - routeU->feederCost) : 0.;
		if (!intraRouteMove)
		{
			if (endsV != endsOf(routeV))
				delta += feederCost(endsV, routeV->rootIds) - routeV->feederCost;
			const int dCountU = (endsU.count > 0) - (routeU->nTerminals > 0);
			const int dCountV = (endsV.count > 0) - (routeV->nTerminals > 0);
			if (data->groupsMin > 0 && (dCountU + dCountV) != 0)
				delta += pricing.groupsPenalty(nNonEmpty + dCountU + dCountV) - pricing.groupsPenalty(nNonEmpty);
		}
		return delta;
	}

	/* CROSSINGS */
	int linkOf(int a, int b) const { return params.pairLink(a, b); }
	int edgeCrossCount(int a, int b) const
	{
		const int e = linkOf(a, b);
		return e >= 0 ? crossCount[e] : 0;
	}
	int crossingDelta(const LinkChange & change) const;	// Change of nCrossings if the move is applied (see LocalSearch.cpp)
	void applyLinkChange(const LinkChange & change);	// Updates the crossing state for an applied move
	void activateLink(int e, int sign, bool markAffected = true); // Adds (sign = 1) or removes (sign = -1) link e from the solution
	// Completes the evaluation of a move priced at delta without its crossings and arm overflows, whose largest
	// gain is crossingGain (the arm penalty included): populates change lazily via buildChange only if the move
	// can still improve. A move that can only improve through the arm penalty it may remove, at most armGain,
	// passes, and commitMove prices its arm overflow exactly.
	template < bool HasCrossings >
	bool finishEvaluation(double & delta, LinkChange & change, double crossingGain, double armGain, std::invocable < LinkChange & > auto && buildChange) const
	{
		if constexpr (!HasCrossings)
			return delta - armGain < -moveEps;
		if (delta - crossingGain > -moveEps) return false;
		buildChange(change);
		delta += penalties.crossing * crossingDelta(change);
		return delta - armGain < -moveEps;
	}

	// A link that a move adds (sign 1) or removes (sign -1), listed in the order of the move's cost formula
	struct SignedLink { int a, b, sign; };
	static constexpr SignedLink added(int a, int b) { return {a, b, 1}; }
	static constexpr SignedLink removed(int a, int b) { return {a, b, -1}; }

	// Prices a move of routeU and routeV (a single route when intraRouteMove) and applies it if it improves.
	// links: the links it changes; crossingsRemoved: the crossings of the links it removes; touchesRoot: whether
	// it may change the ends of the routes, which ends() then returns as a pair (that of routeV ignored within a
	// route); newLoads(): the loads of the routes after it, as a pair; apply(): the change of the nodes. The ends
	// and the loads are only computed for the moves that the cheaper bounds do not prune.
	template < bool HasCrossings, bool ArmPriced, size_t N >
	bool tryMove(const std::array < SignedLink, N > & links, int crossingsRemoved, bool touchesRoot, auto && ends,
		auto && newLoads, auto && apply);

	// Runs one RI sweep over nodeList (and optional empty-route moves when tryEmpty is true)
	// ArmPriced: whether the moves price arm overflow (see armPriced), a template parameter so that the
	// searches without it compile as if it did not exist
	template < bool HasCrossings, bool ArmPriced = false >
	void runRISweep(const std::vector < int > & nodeList, bool tryEmpty, bool ignoreWhenLastModified);

	// Runs SWAP* over routeList (unless ignoreWhenLastModified, restricted to pairs modified since last tested)
	void runSwapStarSweep(const std::vector < int > & routeList, bool ignoreWhenLastModified);

	// Runs RI sweeps over orderNodes, root changes and SWAP* over the whole solution until no move improves.
	// The first loop tests every move unless firstLoopTestsAll is false, when it tests only those involving a
	// route modified since it was last tested, or two routes of different origins, as the later loops do (see
	// markOrigins).
	void runFullSearch(bool firstLoopTestsAll = true);

	// Takes the routes of the loaded solution copied unchanged from a parent (origin 1 or 2) as already tested
	// together and the others (origin 0) as modified since, so that a search whose first loop does not test all
	// moves skips the moves among the routes of one parent, where its local search improved them together.
	// The moves between the routes of different parents are tested once (see riAcrossOrigins).
	void markOrigins(const std::vector < char > & origins);
	bool riAcrossOrigins = false;				// Whether the RI sweep tests the moves between routes of different origins
	bool swapStarAcrossOrigins = false;			// Same for the SWAP* sweep

	// Advances mark, clearing stamps when it would overflow, and returns it
	static int nextStamp(std::vector < int > & stamps, int & mark);

	// Appends to repairRoutes the non-empty routes of the granular neighbors of the terminals of its first
	// nBase routes that do not carry the stamp mark in repairRouteStamp, and stamps them
	void addNeighborRoutes(int nBase, int mark);

	// Fills repairNodes with the terminals of the routes in repairRoutes, in random order
	void collectRepairNodes();

	// Records an applied move and updates the routes. Returns false if the arm guard undid the move.
	template < bool HasCrossings >
	bool commitMove(const LinkChange & change, double expectedDelta);

	/* ARM OVERFLOW */
	// Rings with non-unit inflows are evaluated with the overflow of the larger arm of their optimal split
	// (see Individual::evaluateCompleteCost), but the load of a ring does not tell how a move changes its split.
	// Under armGuard, each move records the sequences of the routes it changes before it is applied
	// (armSnapshot), and commitMove prices the change of their arm overflow and restores them, undoing the
	// move, if it does not pay:
	// - under armPriced (run and repairInfeasible), the arm overflow costs penalties.load per unit, as the load
	//   above the capacity does, and the moves allow in their largest gain for the arm penalty of the routes
	//   they change, so that the moves that reduce it are not pruned before commitMove prices them;
	// - otherwise (repairCrossings, whose input is search-feasible), no move may raise the arm overflow.
	bool armGuard = false;
	bool armPriced = false;						// Price arm overflow at penalties.load instead of forbidding its increase (with armGuard)
	// Arm penalty of routes a and b (b NULL for a move within a), the most a move changing them can remove
	double armSlack(const Route * a, const Route * b) const { return armPriced ? penalties.load * (a->armOver + (b ? b->armOver : 0.)) : 0.; }
	// Sets armGuard and armPriced for the lifetime of a search, and restores them after it
	struct ArmScope
	{
		LocalSearch & ls; bool guard, priced;
		ArmScope(LocalSearch & ls, bool newGuard, bool newPriced) : ls(ls), guard(ls.armGuard), priced(ls.armPriced) { ls.armGuard = newGuard; ls.armPriced = newPriced; }
		~ArmScope() { ls.armGuard = guard; ls.armPriced = priced; }
		ArmScope(const ArmScope &) = delete;	// A copy would restore the flags a second time
		ArmScope & operator=(const ArmScope &) = delete;
	};
	Route * armRouteU = nullptr;					// Routes recorded by armSnapshot (armRouteV is nullptr for a move within one route)
	Route * armRouteV = nullptr;
	std::vector < int > armSequenceU;			// Terminals of armRouteU and armRouteV before the move
	std::vector < int > armSequenceV;
	int armModifiedU = 0, armModifiedV = 0;		// Their whenLastModified before the move
	double armOverflowBefore = 0.;				// Their arm overflow before the move
	double armOverflow(const Route * route) const; // Load of the larger arm of the optimal split of a route above armCapacity
	void armSnapshot(Route * rU, Route * rV);	// Records routes rU and rV (rV NULL or rU for a move within one route)
	void restoreRoute(Route * route, const std::vector < int > & sequence, int whenLastModified);

	/* RELOCATE MOVES */
	// (Legacy notations: move1...move9 from Prins 2004)
	template < bool HasCrossings, bool ArmPriced > bool move1(); // If U is a terminal node, remove U and insert it after V
	template < bool HasCrossings, bool ArmPriced > bool relocatePair(bool tryReversed = true); // If U and X are terminal nodes, remove them and insert (U,X) after V, or else (X,U) if tryReversed

	/* SWAP MOVES */
	template < bool HasCrossings, bool ArmPriced > bool move4(); // If U and V are terminal nodes, swap U and V
	template < bool HasCrossings, bool ArmPriced > bool move5(); // If U, X and V are terminal nodes, swap (U,X) and V
	template < bool HasCrossings, bool ArmPriced > bool move6(); // If (U,X) and (V,Y) are terminal nodes, swap (U,X) and (V,Y)

	/* 2-OPT and 2-OPT* MOVES */
	template < bool HasCrossings, bool ArmPriced > bool move7(); // If route(U) == route(V), replace (U,X) and (V,Y) by (U,V) and (X,Y), or, if U is the start of the route, reverse the part of the route from U to the node before V so that U and V become linked
	template < bool HasCrossings, bool ArmPriced > bool move8(); // If route(U) != route(V), replace (U,X) and (V,Y) by (U,V) and (X,Y)
	template < bool HasCrossings, bool ArmPriced > bool move9(); // If route(U) != route(V), replace (U,X) and (V,Y) by (U,Y) and (V,X)
	template < bool HasCrossings, bool ArmPriced > bool moveReverseSegment(Node * A, Node * B); // Reverse the nodes after A up to B (same route, A visited before B, A possibly the start of the route)

	/* SUB-ROUTINES FOR EFFICIENT SWAP* EVALUATIONS */
	bool swapStar(); // Calculates all SWAP* between routeU and routeV and apply the best improving move
	// Reassign a non-empty route to other roots when hasRootBounds (multi-depot route reassignment,
	// following Vidal, Crainic, Gendreau, Lahrichi & Rei, 2012, Operations Research 60(3):611-624)
	bool moveChangeRoot(Route * route);
	void ensureDeltaRemoval(Route * R1); // Computes deltaRemoval for nodes of R1 once per route modification
	void preprocessInsertions(Route * R1, Route * R2); // Preprocess all insertion costs of nodes of route R1 in route R2
	double exactSwapStarCost(const SwapStarElement & move, LinkChange & change); // Exact penalized change of a SWAP* move (the evaluation that selects it is approximate at the ends of the routes and ignores crossings)
	double sequenceCost(const std::vector < int > & sequence, RootPair roots, double * outLoad = nullptr) const; // Penalized cost of a route visiting the given terminals, without the root penalties

	/* ROUTINES TO UPDATE THE SOLUTIONS */
	static void insertNode(Node * U, Node * V);		// Solution update: Insert U after V
	static void swapNode(Node * U, Node * V) ;		// Solution update: Swap U and V
	static void reverseSegment(Node * first, Node * last);	// Solution update: Reverse the sequence from first to last (same route, first visited before last)
	void updateRouteData(Route * myRoute);			// Updates the preprocessed data of a route

#ifdef HGS_CHECK_MOVES
	// Penalized cost of the solution, recomputed from scratch (for checking the move evaluations)
	double penalizedCostFromScratch() const;
	double runningCost = 0.;						// Penalized cost tracked through the move evaluations (with HGS_CHECK_MOVES)
#endif

	public:

	// Run the local search with the specified penalty values
	void run(Individual & indiv, const Penalties & penalties);

	// Scoped infeasibility repair under elevated penalties: focuses search on routes with load,
	// inter-terminal link, feeder link, or root-bound violations and their 1-hop granular neighbors, falling back to
	// a full sweep only if violations remain. Returns whether the result is search-feasible.
	bool repairInfeasible(Individual & indiv, const Penalties & repairPenalties);

	// Removes the crossings of an individual with local searches whose crossing penalty starts at a tenth
	// of the longest connection and triples while crossings remain, so that the crossings go with the
	// moves that lengthen the solution least, then polishes the routes it changed; the other penalties are
	// those of Params::crossingRepairPenalties. On rings with non-unit inflows, no move may raise the arm
	// overflow (see armGuard). Returns whether the result is feasible.
	bool repairCrossings(Individual & indiv);

	// Loading an initial solution into the local search
	void loadIndividual(const Individual & indiv);

	// Exporting the LS solution into an individual and calculating the penalized cost according to the original penalty weights from Params
	void exportIndividual(Individual & indiv);

	// Prices of the moves, which Split and the crossover of the same thread use as well
	Pricing pricing;

	// Constructor
	LocalSearch(Params & params);

	// Not copyable: the nodes and routes link to each other by pointers into this object's vectors
	LocalSearch(const LocalSearch &) = delete;
	~LocalSearch() = default;
	LocalSearch & operator=(const LocalSearch &) = delete;
};

#endif
