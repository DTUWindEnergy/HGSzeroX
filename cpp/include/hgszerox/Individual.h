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

#ifndef INDIVIDUAL_H
#define INDIVIDUAL_H

#include "LinkBits.h"
#include "Params.h"

// The roots of the feeders of a group: those of its first and of its last terminal (for a radial subtree,
// both the root of its single feeder)
struct RootPair
{
	int first = 0;
	int last = 0;
	bool operator==(const RootPair & other) const { return first == other.first && last == other.last; }
	bool operator!=(const RootPair & other) const { return !(*this == other); }
};

// Feeders and loads of the roots of a solution, for the per-root bounds. A radial subtree puts its feeder and
// its load on its root, a ring at one root its two feeders and its load. A ring between two roots puts a
// feeder on each, and may open anywhere that keeps the n terminals of each arm within the capacity c: each
// root takes at least max(0, n - c) of them, and the other min(n, 2c - n) are free to go to either (with
// unit inflows, the only ones for which rings between two roots meet root capacities, see
// ProblemData::ringsBetweenRoots).
struct RootLoads
{
	std::vector < int > feeders;			// [r] Feeders of root r
	std::vector < double > fixedLoad;		// [r] Load that root r takes wherever the rings open
	std::vector < double > freeLoad;		// [a * R + b], a < b: load of the rings between roots a and b that either may take

	void reset(int nbRoots);
	// Adds sign times the feeders and the load of a non-empty group at the given roots
	void add(const ProblemData & data, RootPair roots, double load, int sign);
	// Feeder counts outside [rootFeedersMin, rootFeedersMax], summed over the roots
	int feederViolation(const ProblemData & data) const;
	// Least load above rootCapacity, summed over the roots, over where the rings between two roots open
	double overflow(const ProblemData & data) const;

private:
	mutable std::vector < int > linkedRoots;	// Scratch of overflow
};

struct EvalIndiv
{
	static constexpr int UNKNOWN_CROSSINGS = -1;

	double penalizedCost = 0.;		// Length plus the penalties of the violations
	int nbGroups = 0;				// Number of groups (non-empty routes)
	double length = 0.;				// Total length of the links and feeders
	double loadViolation = 0.;		// Sum over the groups of their load above groupLoadMax or below groupLoadMin
	int groupsShortfall = 0;		// Number of groups missing below groupsMin
	int rootFeedersViolation = 0;	// Sum over roots of feeder counts outside [rootFeedersMin, rootFeedersMax]
	double rootLoadViolation = 0.;	// Sum over roots of total inflow above rootCapacity
	int nbUnavailable = 0;			// Number of connections that are not available links or feeders
	int nbCrossings = 0;			// Number of pairs of crossing links (UNKNOWN_CROSSINGS when deferred on an infeasible individual)
	bool isFeasible = false;		// Whether there is no violation
	bool isSearchFeasible = false;	// Whether there is no violation but crossings: the feasibility that the genetic search works with

	// Penalized cost under the given penalty weights
	double penalized(const Penalties & penalties) const
	{
		return length + penalties.load * (loadViolation + rootLoadViolation)
			+ penalties.groups * (groupsShortfall + rootFeedersViolation)
			+ penalties.link * nbUnavailable + (nbCrossings > 0 ? penalties.crossing * nbCrossings : 0.);
	}
};

class Individual
{
public:

  double discoveryTime = 0.;												// Active solve seconds when recorded as a candidate solution
  int discoveryIter = 0;													// Iterations of restart discoveryRestart when recorded, counting the one in progress (0: while building its population)
  int discoveryRestart = 0;												// Restarts performed when recorded
  EvalIndiv eval;															// Solution cost parameters
  std::vector < std::vector <int> > chromR ;								// For each group slot, the associated sequence of terminals (complete solution)
  std::vector < RootPair > chromRoot ;										// Explicit roots per group slot (used when data.hasRootBounds)
  LinkBits linkBits;														// Canonical (E + T * R)-bit topology encoding (populated when nbUnavailable == 0)
  std::vector < int > successors ;											// Infeasible-only adjacency for brokenPairsDistance and deferred ensureCrossings
  std::vector < int > predecessors ;										// Infeasible-only adjacency for brokenPairsDistance
  std::vector < std::pair < double, Individual* > > indivsPerProximity ;	// The other individuals in the population, ordered by increasing proximity (sorted by the natural ordering of the pairs, first by distance)
  double biasedFitness;														// Biased fitness of the solution

  // Measuring cost and feasibility of an Individual from the information of chromR (needs chromR filled and access to Params).
  // When knownCrossings >= 0 (e.g. tracked incrementally by LocalSearch), skips recomputing crossings.
  // When !isSearchFeasible and knownCrossings == UNKNOWN_CROSSINGS, defers the crossing scan until ensureCrossings().
  void evaluateCompleteCost(const Params & params, int knownCrossings = EvalIndiv::UNKNOWN_CROSSINGS);

  // Computes eval.nbCrossings if it was deferred (UNKNOWN_CROSSINGS), updating penalizedCost.
  int ensureCrossings(const Params & params);

  // Computes the per-root blockage vector (length R): for each active link e and root r,
  // counts terminals connected to root r whose straight line to r is blocked by e.
  void computeBlockage(const Params & params, std::vector<int> & out, std::vector<uint64_t> & rootMask) const;
  std::vector<int> computeBlockage(const Params & params) const;

  // The groups as sequences of terminals numbered from 0 (as in Problem), each starting from a terminal
  // connected by a feeder: for a radial subtree, the end whose feeder is available, or the shorter
  // feeder if both or neither are
  std::vector < std::vector < int > > groups(const Params & params) const;

  // The roots of each group in groups(params)
  std::vector < RootPair > groupRoots(const Params & params) const;

  // Constructor of an empty individual with allocated route slots
  Individual(const Params & params);

  // Constructor of an individual from groups given as sequences of terminals numbered from 0 (as in
  // Problem and as returned by groups()).
  Individual(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible = false);

  // Constructor of an individual from packed big-endian linkbits (E terminal-link bits + T feeder bits).
  Individual(Params & params, const uint8_t * packedLinkBits, size_t nBytes, bool allowInfeasible = false);

private:

  // Allocates the chromosome structures for an empty solution, without drawing from params.ran
  void allocateChromosomes(const Params & params);
  void initFromGroups(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible, const std::vector < RootPair > * groupRoots = nullptr);
};

// Reconstruct canonical 0-based groups from a valid LinkBits encoding (fed end first; rings oriented with front < back).
// When outGroupRoots is non-null, fills it with the roots of each decoded group.
std::vector < std::vector < int > > decodeGroupsFromLinkBits(const ProblemData & data, const LinkBits & bits, std::vector < RootPair > * outGroupRoots = nullptr);

// Compute the ring splits (the terminals of the first arm of each ring) of a list of 0-based groups at the
// given roots of each group (all at one root if roots is null), empty for radial subtrees: where the arm
// loads balance best, except that under root capacities, rings between two roots open where the capacities need
// them to (see RootLoads). Of two equally balanced splits, a ring between two roots takes the one whose arm at the
// lower-index root is larger (see largerArmFirst), and a ring at a single root opens at the longer link, as
// OptiWindNet does.
std::vector < int > computeRingSplits(const ProblemData & data, const std::vector < std::vector < int > > & groups,
	const std::vector < RootPair > * roots = nullptr);

// Whether the first arm of a ring at these roots takes the larger load when two splits of the ring are
// equally balanced: in a ring between two roots, the arm of the lower-index root does, so that the split
// does not depend on the direction the ring is listed in
inline bool largerArmFirst(RootPair roots) { return roots.first <= roots.last; }

// Best root (0..R-1) for a same-root ring (under per-root bounds) with endpoints first and last (internal indices):
// prefers roots where both feeders are available, then one available, then shortest total length.
inline int bestRingRoot(const ProblemData & data, int first, int last)
{
	const int R = data.nbRoots;
	if (R == 1) return 0;
	if (first == last) return data.bestRoot[first];
	int bestR = 0;
	int bestUnavail = 3;
	double bestLen = std::numeric_limits<double>::infinity();
	for (int r = 0; r < R; r++)
	{
		const size_t kf = size_t(first) * size_t(R) + size_t(r);
		const size_t kl = size_t(last) * size_t(R) + size_t(r);
		const int unavail = (!data.isFeederAvailable[kf]) + (!data.isFeederAvailable[kl]);
		const double len = data.feederLength[kf] + data.feederLength[kl];
		if (unavail < bestUnavail || (unavail == bestUnavail && len < bestLen))
		{
			bestR = r;
			bestUnavail = unavail;
			bestLen = len;
		}
	}
	return bestR;
}

// Whether a radial subtree with these ends is connected at its last terminal rather than its first (at a fixed root)
inline bool isFedAtLastForRoot(const ProblemData & data, int first, int last, int rootIdx)
{
	const int R = data.nbRoots;
	const size_t kf = size_t(first) * size_t(R) + size_t(rootIdx);
	const size_t kl = size_t(last) * size_t(R) + size_t(rootIdx);
	if (data.isFeederAvailable[kf] != data.isFeederAvailable[kl]) return data.isFeederAvailable[kl];
	return data.feederLength[kl] < data.feederLength[kf];
}

// Feeder cost of a group attached to fixed roots: for a ring, the feeder of its first terminal to roots.first
// and that of its last terminal to roots.last; for a radial subtree, that of one of its ends to roots.first,
// as isFedAtLastForRoot chooses
inline double groupFeederCostForRoots(const ProblemData & data, int first, int last, int nbTerminals, RootPair roots, double linkPenalty)
{
	if (nbTerminals == 0) return 0.;
	const int R = data.nbRoots;
	auto cost = [&](int end, int root) {
		const size_t k = size_t(end) * size_t(R) + size_t(root);
		return data.feederLength[k] + (data.isFeederAvailable[k] ? 0. : linkPenalty);
	};
	if (data.topology == Topology::Ringed) return cost(first, roots.first) + cost(last, roots.last);
	if (nbTerminals == 1) return cost(first, roots.first);
	return cost(isFedAtLastForRoot(data, first, last, roots.first) ? last : first, roots.first);
}

// Whether a radial subtree with these ends is connected at its last terminal rather than its first
inline bool isFedAtLast(const ProblemData & data, int first, int last)
{
	if (data.hasAvailableFeeder[first] != data.hasAvailableFeeder[last]) return data.hasAvailableFeeder[last];
	return data.bestFeederLength[last] < data.bestFeederLength[first];
}

// Feeder cost of a group from its first and last terminals (internal indices) and its size: for a
// radial subtree, the cheaper of the available feeders of its ends across all roots (with linkPenalty
// added if neither end has an available feeder); for a ring, the cheapest feeder of each end, to any root
// (twice the same one if it has a single terminal)
inline double groupFeederCost(const ProblemData & data, int first, int last, int nbTerminals, double linkPenalty)
{
	if (nbTerminals == 0) return 0.;
	const double costFirst = data.bestFeederLength[first] + (data.hasAvailableFeeder[first] ? 0. : linkPenalty);
	const double costLast = data.bestFeederLength[last] + (data.hasAvailableFeeder[last] ? 0. : linkPenalty);
	if (data.topology == Topology::Ringed) return costFirst + costLast;
	if (nbTerminals == 1) return costFirst;
	if (data.hasAvailableFeeder[first] != data.hasAvailableFeeder[last])
		return data.hasAvailableFeeder[first] ? costFirst : costLast;
	return std::min<double>(costFirst, costLast);
}
// Roots of a group with these ends when they are not given: a radial subtree at the best root of the end
// it is fed at, a ring at the best root of each end, or, where rings may not connect two roots, at the best
// single root (see bestRingRoot)
inline RootPair defaultRoots(const ProblemData & data, int first, int last)
{
	int root;
	if (data.topology == Topology::Radial) root = data.bestRoot[isFedAtLast(data, first, last) ? last : first];
	else if (data.ringsBetweenRoots) return {data.bestRoot[first], data.bestRoot[last]};
	else root = bestRingRoot(data, first, last);
	return {root, root};
}
#endif
