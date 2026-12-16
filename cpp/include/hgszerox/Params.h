/*MIT License

Copyright(c) 2020 Thibaut Vidal

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files(the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions :

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.*/

#ifndef PARAMS_H
#define PARAMS_H

#include "Blockmap.h"
#include <algorithm>
#include <array>
#include <concepts>
#include <cstdint>
#include <functional>
#include <iostream>
#include <memory>
#include <random>
#include <vector>

// Electrical topology of the groups: a radial subtree is a path from a root through its terminals,
// connected by one feeder at either end; a ring is a path from a root to a root, connected by a feeder at
// each end (a ring of a single terminal by two feeders, as OptiWindNet keeps both arcs of such a ring).
// The two roots of a ring may differ (see ProblemData::ringsBetweenRoots): the link between them is implicit,
// neither a link of the problem nor of any length.
enum class Topology { Radial, Ringed };

// A cable routing problem with R roots, in the terms of OptiWindNet. The terminals are numbered from 0 to
// T - 1, and a solution partitions them into groups (subtrees or rings), each an ordered sequence of
// terminals joined by links and connected to the roots by feeders.
//
// A pair of terminals is an available link only if it is listed in links and not in unavailable, and a
// terminal has a feeder to a root only if that feeder is not in unavailable. A solution using any other
// connection, crossing two of its links, or breaking the bounds of the feeder counts, the group loads or the
// root loads is infeasible: the search penalizes it and never reports it as a feasible solution. A listed link
// or a feeder that is unavailable is priced at its length, and a pair of terminals that is not listed at the
// straight-line length between them.
struct Problem
{
	Topology topology = Topology::Radial;
	int nbRoots = 1;									// Number of roots (R >= 1): the last R rows of VertexC; d2root has T * R entries
	std::vector < std::array < double, 2 > > VertexC;	// Coordinates of the T terminals, then of any extra points (blockage targets), then of the R roots
	std::vector < double > d2root;						// Feeder length of each (terminal, root) pair, terminal-major [t * R + r]
	std::vector < std::array < int, 2 > > links;		// Terminal links, as pairs of terminals (in the order of linkbits)
	std::vector < double > linkLength;					// Length of each link
	std::vector < int > unavailable;					// Unavailable links and feeders, by linkbits position: e for link e, E + t * R + r for
														// the feeder of terminal t to root r
	std::vector < int > blockageTargets;				// Optional (T * R) terminal-major blockage target per (t, r): -1 excludes, otherwise a row
														// of VertexC before the roots: a terminal, or an extra point (e.g. the first bend of an obstructed feeder)
	// Crossings, as OptiWindNet models them: a link of the Delaunay triangulation crosses only the diagonal of the
	// quadrilateral around it, and the diagonals across the sides of a triangle cross each other inside it
	std::vector < std::array < int, 2 > > crossingPairs;	// Links that cross, each link in at most one pair (a Delaunay link and its diagonal)
	std::vector < std::array < int, 3 > > crossingTriples;	// Links that cross pairwise, -1 for a missing member, each link in at most
															// two triples (the diagonals across the sides of a triangle)
	std::vector < int > inflow;							// Inflow (load) of each terminal (empty if one each)
	int capacity = 0;									// Maximum load of a radial subtree or of each arm of a ring
	bool balanced = false;								// Keep group loads within [floor(T / g), ceil(T / g)] (unit inflows only)
	int feedersMin = 0;									// Minimum number of feeders: one per radial subtree, two per ring (rounded up to even)
	int feedersMax = -1;								// Maximum number of feeders (-1 if unlimited; rounded down to even if ringed)
	std::vector < int > rootFeedersMin;					// Optional per-root minimum number of feeders (empty or length R): one per radial subtree, two per ring
	std::vector < int > rootFeedersMax;					// Optional per-root maximum number of feeders (empty or length R; -1 if unlimited)
	std::vector < int > rootCapacity;					// Optional per-root maximum total inflow (empty or length R; <= 0 if unlimited): a ring
														// between two roots may open anywhere its arms stay within capacity (see RootLoads)
};

// Non-owning view of a Problem's arrays, allowing callers (such as Python bindings) to pass contiguous buffers
// straight to prepareProblem() without copying them into intermediate std::vectors.
struct ProblemView
{
	BlockmapInput geometry;			// Roots, coordinates, links and blockage targets (prepareProblem sets nbTerminals from d2root and
									// linkAvailable from unavailable)
	Topology topology = Topology::Radial;
	std::span < const double > d2root;
	std::span < const double > linkLength;
	std::span < const int > unavailable;
	std::span < const std::array < int, 2 > > crossingPairs;
	std::span < const std::array < int, 3 > > crossingTriples;
	std::span < const int > inflow;
	int capacity = 0;
	bool balanced = false;
	int feedersMin = 0;
	int feedersMax = -1;
	std::span < const int > rootFeedersMin;
	std::span < const int > rootFeedersMax;
	std::span < const int > rootCapacity;
};

// Weights of the penalties of the infeasible solutions, adapted through the search
struct Penalties
{
	double load = 1.;		// Per unit of group load outside [groupLoadMin, groupLoadMax]
	double groups = 1.;		// Per group missing below groupsMin, or per feeder of a root outside [rootFeedersMin, rootFeedersMax]
	double link = 1.;		// Per connection that is not available
	double crossing = 0.;	// Per pair of crossing links (zero in the genetic search, which leaves crossings to the repair of its outputs)

	Penalties scaled(double factor) const { return {load * factor, groups * factor, link * factor, crossing * factor}; }
};

// Data of a problem, prepared for the search and shared (read-only) by every thread. Internally, index 0
// is the root and index t + 1 is terminal t.
struct ProblemData
{
	int capacity;										// Maximum load of a radial subtree or of each arm of a ring
	int armCapacity;
	Topology topology;
	int nbTerminals;
	int nbRoots = 1;
	int groupLoadMax;
	int groupLoadMin;
	int feedersPerGroup() const { return topology == Topology::Ringed ? 2 : 1; } // A radial subtree has one feeder, a ring two
	// Load of a group above groupLoadMax or below groupLoadMin (none for an empty group)
	double groupLoadViolation(double load) const
	{
		return std::max<double>(0., load - groupLoadMax) + (load > 0. ? std::max<double>(0., groupLoadMin - load) : 0.);
	}
	int groupsMin;										// Minimum number of groups: the groups of feedersMin, rounded up
	int maxGroups;										// Number of group slots: the groups of feedersMax, rounded down, or a default when unlimited
	bool hasRootBounds = false;							// True when R > 1 and any per-root feeder or capacity bound is active
	std::vector < int > rootFeedersMin;					// [r] Minimum feeders at root r (0 if unconstrained)
	std::vector < int > rootFeedersMax;					// [r] Maximum feeders at root r (INT_MAX if unconstrained)
	std::vector < double > rootCapacity;				// [r] Maximum total inflow at root r (+inf if unconstrained)
	bool ringsBetweenRoots = false;						// Whether a ring may connect two roots: unless root capacities are bounded and
														// the inflows unequal, when the load a ring puts on each root depends on where it opens
	double totalInflow;
	double maxInflow;
	double maxLength;									// Longest available link or feeder
	double lengthEps = 0.;								// Scale-relative length tolerance (1e-9 * maxLength)
	bool hasCrossings;									// Whether any two links cross

	std::vector < double > inflow;						// [i] for i in 1..T (inflow[0] = 0)
	std::vector < double > feederLength;				// [i * R + r] Feeder length
	std::vector < char > isFeederAvailable;				// [i * R + r]
	std::vector < int > bestRoot;						// [i] Best root for terminal i (available feeder first, then shortest length)
	std::vector < double > bestFeederLength;			// [i] feederLength[i * R + bestRoot[i]]
	std::vector < char > hasAvailableFeeder;			// [i] isFeederAvailable[i * R + bestRoot[i]]

	// Dense (T + 1) x (T + 1) matrices over the internal indices; the row and the column of the root are
	// zero, so that the connections to the root weigh nothing in a sum of link lengths
	std::vector < double > pairLength;					// Link length, or straight-line length if not a listed link
	std::vector < int > pairLink;						// Index of the available link (>= 0), -1 if unavailable terminal pair, -2 if root or self

	int nbLinks = 0;
	int nbAvailableLinks = 0;
	int nbLinkBits = 0;									// nbLinks + nbTerminals * nbRoots

	std::vector < int > linkU, linkV;					// Internal indices of the ends of each link
	int blockmapWords = 0;								// Words per (link, root) terminal blockage bitset (0 if none)
	std::vector < uint64_t > linkBlockmap;				// [(e * R + r) * blockmapWords + w] LSB-first terminal blockage bitsets
	// Crossings: a link crosses at most its mate and the other members of two triples, so at most five links
	std::vector < int > crossMate;						// [e] Link crossing e in a crossing pair (-1 if none)
	std::vector < std::array < int, 2 > > linkTriples;	// [e] Crossing triples of link e (-1 padded, the first slot filled first)
	std::vector < std::array < int, 3 > > triples;		// [q] Links of crossing triple q (-1 padded, the missing member last)

	// Whether link e crosses any link
	bool hasCrossing(int e) const { return crossMate[e] >= 0 || linkTriples[e][0] >= 0; }

	static bool crossesIn(const std::vector < int > & mate, const std::vector < std::array < int, 2 > > & triplesOf, int e, int f)
	{
		if (mate[e] == f) return true;
		const auto & te = triplesOf[e];
		const auto & tf = triplesOf[f];
		return (te[0] >= 0 && (te[0] == tf[0] || te[0] == tf[1])) || (te[1] >= 0 && (te[1] == tf[0] || te[1] == tf[1]));
	}

	// Whether links e and f cross: they are mates or share a triple (two links share at most one)
	bool isCrossing(int e, int f) const { return crossesIn(crossMate, linkTriples, e, f); }

	// Calls visit(f) for each link f crossing link e, each once
	void forEachCrossing(int e, std::invocable < int > auto && visit) const
	{
		if (crossMate[e] >= 0) visit(crossMate[e]);
		for (int q : linkTriples[e])
		{
			if (q < 0) break;
			for (int f : triples[q])
				if (f >= 0 && f != e) visit(f);
		}
	}

	std::vector < std::vector < int > > neighbors;		// [i] Terminals linked to i, by increasing index
};

std::shared_ptr<const ProblemData> prepareProblem(const ProblemView & problem);
std::shared_ptr<const ProblemData> prepareProblem(const Problem & problem);

// Parameters of the genetic search: AlgorithmParameters{} holds the defaults
struct AlgorithmParameters {
	int mu = 25;					// Minimum population size
	int lambda = 40;				// Number of solutions created before reaching the maximum population size (i.e., generation size)
	int nbElite = 4;				// Number of elite individuals
	int nbClose = 5;				// Number of closest solutions/individuals considered when calculating diversity contribution

	int nbIterPenaltyManagement = 100;	// Number of iterations between penalty updates
	double targetFeasible = 0.2;		// Reference proportion for the number of feasible individuals, used for the adaptation of the penalty parameters
	double penaltyDecrease = 0.85;		// Multiplier used to decrease penalty parameters if there are sufficient feasible individuals
	double penaltyIncrease = 1.2;		// Multiplier used to increase penalty parameters if there are insufficient feasible individuals

	int seed = 0;					// Random seed

	// Stopping and restart criteria:
	// The search stops as soon as any active limit is reached:
	//   1. timeLimit > 0 and the active solve time of the solve reaches timeLimit ("time_limit"; see Params::activeSeconds),
	//   2. maxIter > 0 and total iterations reach maxIter ("iteration_limit"), or
	//   3. nbIterNoImprovement consecutive iterations pass without a relative cost improvement
	//      of at least minRelImprovement after maxRestarts restarts have already been performed
	//      ("no_improvement").
	// When stagnation occurs before maxRestarts is reached (or whenever maxRestarts == -1), the
	// population is restarted and the no-improvement counter resets. At least one stopping
	// criterion must be active (timeLimit > 0, maxIter > 0, or maxRestarts >= 0).
	int nbIterNoImprovement = 5000;	// Consecutive iterations without improvement before restarting or stopping
	double minRelImprovement = 1e-12;// Minimum relative cost improvement required to reset the no-improvement counter (in [0, 1))
	int maxRestarts = -1;			// Maximum population restarts on stagnation (-1 = unlimited, 0 = stop on first stagnation)
	int maxIter = 0;				// Total iteration limit across restarts (0 = inactive)
	int nbIterTraces = 500;			// Number of iterations between traces display during HGS execution
	double timeLimit = 0.;			// Limit on the active solve time in seconds: its CPU time plus the time its threads wait for each other, which matches the wall-clock time on an idle machine (see Params::activeSeconds); 0 = inactive
	bool useSwapStar = true;		// Use SWAP* local search or not
	int numThreads = 1;				// Number of threads breeding and improving offspring (1 = all in the calling thread)
	int poolSize = 65;				// Maximum number of solutions in the pool of feasible solutions (see Population::getFeasiblePool)
	int poolMaxDominators = 2;		// Maximum number of other pool entries that may dominate a solution in length and per-root blockage
	bool autotune = true;			// Size the population for the budget (see Population::decideTuning): false keeps mu, lambda and 4 * mu initial individuals
};

// CPU time used so far by the calling thread, in seconds (Windows: sampled at clock ticks)
double threadCpuSeconds();

class Params
{
public:

	/* PARAMETERS OF THE GENETIC ALGORITHM */
	bool verbose;                       // Controls verbose level through the iterations
	AlgorithmParameters ap;	            // Main parameters of the HGS algorithm
	std::ostream* logStream;            // Per-instance log output stream

	/* PROBLEM DATA, SHARED WITH THE COPIES OF THESE PARAMETERS */
	std::shared_ptr < const ProblemData > data;
	const ProblemData & d() const { return *data; }

	/* ADAPTIVE PENALTY COEFFICIENTS */
	Penalties penalties;
	Penalties penaltiesMin;				// Bounds of the adaptation: 1e-4 and 1e4 times the initial values, which scale with the lengths
	Penalties penaltiesMax;

	/* START TIME OF THE ALGORITHM */
	double cpuStart;					// CPU time of the constructing thread, which runs the solve, at construction
	std::function < double() > parallelClock; // Active solve time of a parallel solve, installed while it runs (see Genetic::search)

	/* RANDOM NUMBER GENERATOR */
	std::minstd_rand ran;               // Using the fastest and simplest LCG. The quality of random numbers is not critical for the LS, but speed is

	/* NEIGHBORHOOD RESTRICTION, SHUFFLED BY THE LOCAL SEARCH */
	std::vector < std::vector < int > > correlatedVertices;

	/* SHORTHANDS */
	int nbTerminals;
	int maxGroups;
	Topology topology;

	// Length of the connection between internal indices i and j, the root weighing nothing
	inline double pairLength(int i, int j) const { return data->pairLength[i * stride + j]; }
	inline int pairLink(int i, int j) const { return data->pairLink[i * stride + j]; }

	// Validates the problem and prepares its data.
	// Throws std::invalid_argument if the problem is malformed or cannot be feasible (e.g. the group
	// bounds cannot accommodate the inflow), if the lengths are on a scale that risks numerical
	// instability, or if ap.numThreads is below 1.
	Params(const Problem & problem, const AlgorithmParameters & ap, bool verbose = false, std::ostream & logStream = std::cout);

	Params(std::shared_ptr<const ProblemData> prepared, const AlgorithmParameters & ap, bool verbose = false, std::ostream & logStream = std::cout);

	// Penalty weights of the repair of the crossings of an individual (see LocalSearch::repairCrossings),
	// which sets the crossing penalty itself: ten times the current ones, with a link penalty of at least
	// 100 times the longest connection. The individual to repair has no unavailable link, and one in the
	// result fails the repair: the floor keeps an unavailable link costlier than four crossings at the top
	// of the escalation of the crossing penalty, which the adaptive link penalty may fall below
	Penalties crossingRepairPenalties() const
	{
		Penalties repair = penalties.scaled(10.);
		repair.link = std::max(repair.link, 100. * data->maxLength);
		repair.crossing = 0.;
		return repair;
	}

	// Penalty weights of the repair of an infeasible individual (see LocalSearch::repairInfeasible): ten times the
	// given ones, with a link penalty of at least the longest connection. Few offspring use an unavailable
	// connection, so the adaptive link penalty decays to its floor, 1e-4 times the longest connection, at which
	// ten times it leaves the repair little reason to remove one
	Penalties infeasibleRepairPenalties(const Penalties & current) const
	{
		Penalties repair = current.scaled(10.);
		repair.link = std::max(repair.link, data->maxLength);
		return repair;
	}

	// Active solve time of the solve since construction, which ap.timeLimit bounds: the CPU time of its threads
	// plus the time they spend waiting for each other, averaged over them. On an idle machine each thread is either
	// running or waiting for another, so active solve time equals wall-clock time; under load, the time other
	// processes take is not counted. A single-threaded solve runs in the calling thread and never waits: its active
	// solve time is the CPU time of that thread.
	double activeSeconds() const { return parallelClock ? parallelClock() : threadCpuSeconds() - cpuStart; }

	// Whether the active solve time has reached ap.timeLimit (never if there is none)
	bool isTimeUp() const { return ap.timeLimit > 0. && activeSeconds() >= ap.timeLimit; }

	std::ostream & log() const { return *logStream; }

private:
	int stride;
};
#endif
