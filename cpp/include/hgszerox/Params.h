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

#include "AlgorithmParameters.h"
#include <algorithm>
#include <array>
#include <climits>
#include <functional>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <ostream>
#include <random>
#include <sstream>
#include <string>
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
// A pair of terminals is an available link only if it is listed in links with a finite linkLength, and a
// terminal has a feeder to a root only if its d2root is finite. A solution using any other connection,
// crossing two of its links, or breaking the bounds of the feeder counts, the group loads or the root loads
// is infeasible: the search penalizes it and never reports it as a feasible solution. A connection that is
// not available is priced at the straight-line length between its ends.
struct Problem
{
	Topology topology = Topology::Radial;
	int nbRoots = 1;									// Number of roots (R >= 1); VertexC has T + R rows and d2root has T * R entries
	std::vector < std::array < double, 2 > > VertexC;	// Coordinates of the terminals followed by those of the roots (T + R rows)
	std::vector < double > d2root;						// Feeder length of each (terminal, root) pair, terminal-major [t * R + r] (+inf if unavailable)
	std::vector < std::array < int, 2 > > links;		// Terminal links, as pairs of terminals (in the order of linkbits)
	std::vector < double > linkLength;					// Length of each link (+inf if unavailable)
	std::vector < int > blockageTargets;				// Optional (T * R) terminal-major blockage target per (t, r): -1 excludes, 0..T-1 terminal, T..T+M-1 blockageCoords
	std::vector < std::array < double, 2 > > blockageCoords; // Optional (M, 2) extra blockage target coordinates (e.g. first bends for obstructed feeders)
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
	Topology topology = Topology::Radial;
	int nbRoots = 1;
	const double * vertexC = nullptr;					// Flattened (nbVertices, 2) row-major coordinates
	size_t nbVertices = 0;
	const double * d2root = nullptr;
	size_t nbD2root = 0;
	const std::array < int, 2 > * links = nullptr;
	size_t nbLinks = 0;
	const double * linkLength = nullptr;
	size_t nbLinkLength = 0;
	const int * blockageTargets = nullptr;
	size_t nbBlockageTargets = 0;
	const double * blockageCoords = nullptr;
	size_t nbBlockageCoords = 0;
	const std::array < int, 2 > * crossingPairs = nullptr;
	size_t nbCrossingPairs = 0;
	const std::array < int, 3 > * crossingTriples = nullptr;
	size_t nbCrossingTriples = 0;
	const int * inflow = nullptr;
	size_t nbInflow = 0;
	int capacity = 0;
	bool balanced = false;
	int feedersMin = 0;
	int feedersMax = -1;
	const int * rootFeedersMin = nullptr;
	size_t nbRootFeedersMin = 0;
	const int * rootFeedersMax = nullptr;
	size_t nbRootFeedersMax = 0;
	const int * rootCapacity = nullptr;
	size_t nbRootCapacity = 0;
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
	std::vector < double > feederLength;				// [i * R + r] Feeder length (straight-line length if unavailable)
	std::vector < char > isFeederAvailable;				// [i * R + r]
	std::vector < int > bestRoot;						// [i] Best root for terminal i (available feeder first, then shortest length)
	std::vector < double > bestFeederLength;			// [i] feederLength[i * R + bestRoot[i]]
	std::vector < char > hasAvailableFeeder;			// [i] isFeederAvailable[i * R + bestRoot[i]]

	// Dense (T + 1) x (T + 1) matrices over the internal indices; the row and the column of the root are
	// zero, so that the connections to the root weigh nothing in a sum of link lengths
	std::vector < double > pairLength;					// Link length, or straight-line length if not a link
	std::vector < int > pairLink;						// Index of the link (>= 0), -1 if unavailable terminal pair, -2 if root or self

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

	// Whether links e and f cross: they are mates or share a triple (two links share at most one)
	bool isCrossing(int e, int f) const
	{
		if (crossMate[e] == f) return true;
		const auto & te = linkTriples[e];
		const auto & tf = linkTriples[f];
		return (te[0] >= 0 && (te[0] == tf[0] || te[0] == tf[1])) || (te[1] >= 0 && (te[1] == tf[0] || te[1] == tf[1]));
	}

	// Calls visit(f) for each link f crossing link e, each once
	template < class Visit >
	void forEachCrossing(int e, Visit && visit) const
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
	std::function < double() > parallelClock; // Active solve time of a parallel solve, installed while it runs (see Genetic::runParallel)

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
	// Length of the connection, plus linkPenalty if it is not a link
	inline double pairCost(int i, int j, double linkPenalty) const
	{
		const int k = i * stride + j;
		return data->pairLength[k] + (data->pairLink[k] == -1 ? linkPenalty : 0.);
	}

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
	// processes take is not counted. A serial solve has a single thread and no waits: its active solve time is
	// the CPU time of the calling thread.
	double activeSeconds() const { return parallelClock ? parallelClock() : threadCpuSeconds() - cpuStart; }

	// Whether the active solve time has reached ap.timeLimit (never if there is none)
	bool isTimeUp() const { return ap.timeLimit > 0. && activeSeconds() >= ap.timeLimit; }

	std::ostream & log() const { return *logStream; }

private:
	int stride;
};
#endif
