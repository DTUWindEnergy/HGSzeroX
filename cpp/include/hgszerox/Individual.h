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

struct EvalIndiv
{
	static constexpr int UNKNOWN_CROSSINGS = -1;

	double penalizedCost = 0.;		// Length plus the penalties of the violations
	int nbGroups = 0;				// Number of groups (non-empty routes)
	double length = 0.;				// Total length of the links and feeders
	double loadViolation = 0.;		// Sum over the groups of their load above groupLoadMax or below groupLoadMin
	int groupsShortfall = 0;		// Number of groups missing below groupsMin
	int nbUnavailable = 0;			// Number of connections that are not available links or feeders
	int nbCrossings = 0;			// Number of pairs of crossing links (UNKNOWN_CROSSINGS when deferred on an infeasible individual)
	double blockage = 0.;			// Sum of the blockage of the links
	bool isFeasible = false;		// Whether there is no violation
	bool isSearchFeasible = false;	// Whether there is no violation but crossings: the feasibility that the genetic search works with

	// Penalized cost under the given penalty weights
	double penalized(const Penalties & penalties) const
	{
		return length + penalties.load * loadViolation + penalties.groups * groupsShortfall
			+ penalties.link * nbUnavailable + (nbCrossings > 0 ? penalties.crossing * nbCrossings : 0.);
	}
};

class Individual
{
public:

  double discoveryTime = 0.;
  EvalIndiv eval;															// Solution cost parameters
  std::vector < std::vector <int> > chromR ;								// For each group slot, the associated sequence of terminals (complete solution)
  LinkBits linkBits;														// Canonical (E + T)-bit topology encoding (populated iff isSearchFeasible)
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
  void initFromGroups(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible);
};

// Reconstruct canonical 0-based groups from a valid LinkBits encoding (fed end first; rings oriented with front < back).
// When outGroupRoots is non-null, fills it with the roots of each decoded group.
std::vector < std::vector < int > > decodeGroupsFromLinkBits(const ProblemData & data, const LinkBits & bits, std::vector < RootPair > * outGroupRoots = nullptr);

// Compute arm-capacity ring splits for a list of 0-based groups (empty if data.armCapacity == 0), at the
// given roots of each group (all at one root if roots is null).
std::vector < int > computeRingSplits(const ProblemData & data, const std::vector < std::vector < int > > & groups,
	const std::vector < RootPair > * roots = nullptr);

// Whether the first arm of a ring at these roots takes the larger load when two splits of the ring are
// equally balanced: in a ring between two roots, the arm of the lower-index root does, so that the split
// does not depend on the direction the ring is listed in
inline bool largerArmFirst(RootPair roots) { return roots.first <= roots.last; }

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
#endif
