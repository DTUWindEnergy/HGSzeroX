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

#ifndef SPLIT_H
#define SPLIT_H

#include "Params.h"
#include "Individual.h"

// Cuts the giant tour of an individual into groups of consecutive terminals, at least cost.
//
// A group costs the lengths of its links and feeders plus the penalties of its load and of its
// connections that are not available, under the penalty weights of the parameters. The feeder of a
// radial subtree goes to the cheaper of its ends, which makes the cost of a group depend on both of
// its ends: the Bellman algorithm used here handles that, at a cost bounded by the number of terminals
// times the largest group considered (load up to 1.5 groupLoadMax). Crossings are ignored, since
// they depend on pairs of groups.
class Split
{

 private:

 const Params & params ;

 std::vector < double > potential;	// potential[k * (T + 1) + j]: least cost of cutting the first j terminals into k groups
 std::vector < int > pred;			// Position where the last of these groups starts
 std::vector < int > tour;			// Giant tour, as internal indices from position 1
 std::vector < double > prefixLinkCost;	// Cumulative pairCost along tour (from position 1)
 std::vector < double > prefixLoad;		// Cumulative inflow along tour (from position 1)
 std::vector < double > tourFeederCost;	// Penalized feeder cost of tour[p]
 std::vector < char > tourFeederAvail;	// Whether tour[p] has an available feeder
 std::vector < int > nbGroups;			// Scratch group counts for splitUnlimited

 // Least cost of cutting the tour into groups, with the number of groups unconstrained; returns that
 // number, or -1 if no cut stays within the load allowance
 int splitUnlimited();

 // Least cost of cutting the tour into k groups for every k up to maxK, written to row k of potential
 // (including the penalty of the groups missing below groupsMin); returns whether any cut stays within
 // the load allowance
 bool splitLimited(int maxK, bool isLoadBounded);

 // Calls visit(j, cost) for every group of the terminals at positions i + 1 to j of the tour
 template < std::invocable < int, double > Visitor >
 void forEachGroup(int i, bool isLoadBounded, Visitor visit) const;

public:

  // Fills the groups of indiv by cutting a random shuffled giant tour, trying first an unconstrained
  // number of groups and, if that breaks the group count bounds, the best count up to
  // max(nbMaxGroups, the trivial bin packing bound, groupsMin); then optionally evaluates indiv
  void generalSplit(Individual & indiv, int nbMaxGroups, std::minstd_rand & rng, bool evaluate = true);

  // Constructor
  Split(const Params & params);

};
#endif
