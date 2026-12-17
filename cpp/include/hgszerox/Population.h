// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#ifndef POPULATION_H
#define POPULATION_H

#include "Individual.h"
#include "LocalSearch.h"

using SubPopulation = std::vector <Individual*> ;

// Compact snapshot of a feasible solution kept in the output pool.
// linkBits alone identifies the topology and decodes groups/ringSplits on demand.
struct PoolRecord
{
   LinkBits linkBits;
   double length = 0.;
   std::vector < int > blockage;
};

// Broken pairs distances between the members of a subpopulation, by slot, with the nClose smallest ones of
// each member, whose average is its diversity contribution. A member takes a slot (Individual::proximitySlot)
// on insertion and frees it on removal. The distances of a new member are the only ones computed; a removal
// changes the nearest ones only of the members that had the removed one among them, which get the next nearest
// one from the stored rows. A member's contribution is kept until its nearest members change.
class ProximityTable
{
   public:

   explicit ProximityTable(int nClose) : nClose(nClose) {}

   // Takes a free slot for a new member, with no distances yet: link it to each other member
   int acquire();

   // Records the distance between the members of slots a and b
   void link(int a, int b, double distance);

   // Frees the slot of a removed member
   void release(int slot);

   // Frees every slot
   void clear();

   // Diversity contribution of the member of slot: its average distance to its nClose nearest other members (all
   // of them if fewer), kept between changes of its nearest members. Undefined for the only member.
   double contribution(int slot)
   {
      if (isStale[size_t(slot)]) refreshContribution(slot);
      return contributions[size_t(slot)];
   }

   private:

   struct Neighbor
   {
      double distance;
      int slot;
   };

   int nClose;
   int capacity = 0;
   std::vector < double > distances;            // capacity x capacity, by slot (only rows and columns of members are valid)
   std::vector < Neighbor > nearest;            // capacity x nClose, by slot: its nNearest nearest members, by increasing distance
   std::vector < int > nNearest;                // By slot
   std::vector < double > contributions;        // By slot: contribution(slot) unless isStale
   std::vector < uint8_t > isStale;             // By slot: whether its nearest members changed since contributions
   std::vector < int > members;                 // Slots in use
   std::vector < int > freeSlots;

   // Offers b at distance to the nearest members of a
   void offer(int a, int b, double distance);

   // Recomputes contributions[slot]
   void refreshContribution(int slot);

   // Grows the table to at least the given number of slots, keeping the distances and nearest members
   void grow(int minCapacity);
};

class Population
{
   private:

   // Fixed-size sliding window tracking recent constraint feasibility in O(1) without heap churn
   struct FeasibilityWindow
   {
      std::vector < uint8_t > values;
      size_t head = 0;
      int countTrue = 0;

      explicit FeasibilityWindow(int size) : values(size_t(size), 1), countTrue(size) {}

      void push(bool value)
      {
         countTrue += int(value) - int(values[head]);
         values[head] = uint8_t(value);
         if (++head == values.size()) head = 0;
      }

      double fraction() const { return double(countTrue) / double(values.size()); }
   };

   // What the population keeps about the diversity of a subpopulation
   struct Diversity
   {
      ProximityTable proximity;                 // Distances between its members
      std::vector < double > contributions;     // Diversity contributions of its members, by position, unless isContributionsStale
      bool isContributionsStale = true;         // Whether it changed since contributions
      std::vector < std::pair < double, int > > ranking; // (-contribution, position) of its members by increasing order, as of the last removal
                                                // (positions up to date, contributions possibly not), unless isRankingStale
      bool isRankingStale = true;               // Whether its order changed in another way than by insertions and removals
      long nAdmitted = 0;                       // Members it has taken, for Individual::admission

      explicit Diversity(int nClose) : proximity(nClose) {}
   };

   Params & params ;							// Problem parameters
   LocalSearch & localSearch;					// Local search of the calling thread, which repairs the crossings of given solutions
   SubPopulation feasibleSubpop;			    // Feasible subpopulation, kept ordered by increasing penalized cost
   SubPopulation infeasibleSubpop;		        // Infeasible subpopulation, kept ordered by increasing penalized cost
   Diversity feasibleDiversity;                 // Diversity of feasibleSubpop
   Diversity infeasibleDiversity;               // Diversity of infeasibleSubpop
   FeasibilityWindow listFeasibilityLoad ;		// Load feasibility of recent individuals generated by LS
   FeasibilityWindow listFeasibilityGroups ;	// Group count feasibility of recent individuals generated by LS
   FeasibilityWindow listFeasibilityLinks ;		// Availability of the connections of recent individuals generated by LS
   std::vector < double > fitnessBuffer;        // Scratch buffer of removeWorstBiasedFitness: biased fitness by position
   Individual bestSolutionRestart;              // Best solution found during the current restart of the algorithm, as the genetic search sees it (crossings allowed)
   std::unique_ptr<Individual> crossingFallback;
   Individual bestSolutionOverall;              // Best feasible solution (without crossings) found during the complete execution of the algorithm
   std::vector < PoolRecord > feasiblePool;     // Feasible solutions that few others dominate in (length, blockage[0..R-1]), ordered by increasing length
   std::vector < int > blockageScratch;         // Scratch buffer for offerToPool blockage evaluation
   std::vector < uint64_t > rootMaskScratch;    // Scratch buffer for offerToPool per-root terminal masks
   std::vector < uint64_t > repairedCrossingHashes; // Sorted linkBits hashes already submitted to repairCrossings in this restart
   std::vector < Individual * > freeIndividuals; // Recycled Individual slots to avoid per-iteration new/delete and chromR churn
   int subpopSizeGiven;                         // ap.subpopSize as given, before any autotune decision
   int initialSize = -1;                        // Individuals of an initial population; -1 until autotune decides

   // Records a feasible, distinct indiv if at most ap.poolMaxDominators members dominate it,
   // evicting members whose number of dominators exceeds that limit.
   void offerToPool(const Individual & indiv);

   // The diversity of feasibleSubpop or infeasibleSubpop, and the distances between its members
   Diversity & diversityOf(const SubPopulation & pop) { return &pop == &feasibleSubpop ? feasibleDiversity : infeasibleDiversity; }
   ProximityTable & proximityOf(const SubPopulation & pop) { return diversityOf(pop).proximity; }
   const ProximityTable & proximityOf(const SubPopulation & pop) const { return &pop == &feasibleSubpop ? feasibleDiversity.proximity : infeasibleDiversity.proximity; }

   /* BIASED FITNESS
    * The biased fitness of the member at position i of pop (ordered by penalized cost) with n members combines
    * its cost rank i / (n - 1) with its diversity rank d / (n - 1), where d is its position in the decreasing
    * order of diversity contribution, ties going to the lower cost position: it is i / (n - 1) +
    * (1 - nElite / n) * d / (n - 1), only the cost rank if n <= nElite, and 0 if n == 1. Lower is better.
    * Nothing stores it: a tournament needs it for two members only, which counting gives without sorting
    * the subpopulation, and survivor selection keeps a ranking by contribution from one removal to the next. */

   // Biased fitness of the member at position i of pop
   double biasedFitness(const SubPopulation & pop, int i);

   // Biased fitness of the member at position i of a subpopulation of n members, at position d in the decreasing
   // order of contribution
   double biasedFitness(int i, int d, int n) const;

   // The diversity contributions of the members of pop, by position
   const std::vector < double > & contributionsOf(const SubPopulation & pop);

   /* SURVIVOR SELECTION
    * HGS-CVRP lets a subpopulation grow from mu to mu + lambda members, then removes the worst ones by biased
    * fitness, one at a time, until mu are left. Here a subpopulation holds subpopSize members, and each
    * insertion beyond that removes one: the worst by biased fitness among the members past their grace
    * period, which ends once gracePeriod more members have entered after them. The best member is never
    * removed; of equally bad ones, the first. With subpopSize = mu + lambda / 2 and gracePeriod = lambda / 2,
    * the size of a subpopulation, how long a member stays and how long a newcomer is safe are on average those
    * of HGS-CVRP, but the removals come one per insertion instead of lambda at once: the parents a tournament
    * draws from change little from one insertion to the next, and
    * the master thread of a parallel search has no burst of removals to do while the workers wait.
    * Between two removals, the positions after an inserted or removed member move together and only a few
    * contributions change, so the ranking by contribution stays almost sorted, and an insertion sort restores
    * its order. */

   // Removes the worst member of pop in terms of biased fitness among those past their grace period
   void removeWorstBiasedFitness(SubPopulation & pop);

   // Brings the ranking of the diversity of pop up to date with the contributions of its members
   void updateRanking(SubPopulation & pop);

   // Records a feasible individual (without crossings) as a solution of the run: it may become the best
   // one and enter the pool
   void offerOutput(const Individual & indiv);

   // Stamps indiv with the time and search position (nRestarts, iterInRestart) of its recording
   void stampDiscovery(Individual & indiv) const;

   // Shared by addIndividual overloads
   bool addIndividual (Individual * myIndividual, bool updateFeasible);

   public:

   // Position of the search, stamped on the recorded candidates; maintained by Genetic
   int nRestarts = 0;							// Restarts performed so far
   int iterInRestart = 0;						// Iterations of the current restart, counting the one in progress

   /* AUTOTUNE (see AlgorithmParameters::autotune)
    * The fewer GA iterations a budget affords, the better a smaller population does: below about 1,000
    * iterations, halving the subpopulations and the grace period and starting from as many individuals as a
    * halved subpopulation holds gives shorter networks, and up to about 2,500, starting from subpopSize
    * individuals instead of 2 * subpopSize does (measurements of 2026-12-09 on OptiWindNet problems,
    * artifacts/search-experiments/short_time, made with HGS-CVRP's mu and lambda and initial populations of
    * 24, 2 * mu and 4 * mu individuals, within 10% of these). The decision is taken once per solve,
    * after the first probeSize() initial individuals, which every level builds, from their cost and the
    * budget left; it holds for the restarts. */
   std::string tuning = "off";                  // "off", or the level chosen: "short", "medium" or "long" ("pending" until decided)

   // Initial individuals built before autotune decides: those of the short level
   int probeSize() const { return std::max(2, subpopSizeGiven / 2); }

   // Individuals of an initial population, or -1 while autotune has not decided
   int initialTarget() const { return initialSize; }

   // Chooses the level from the active solve time of one initial individual (0 if unmeasured), the individuals of
   // the population so far and the active solve time left to the solve over all its workers (thread-seconds), and
   // applies it to params.ap.subpopSize, params.ap.gracePeriod and the initial size. Without autotune, keeps the
   // parameters and 2 * subpopSize initial individuals
   void decideTuning(double perIndividual, int built, double remainingThreadSeconds);

   // Whether to build initial individuals beyond the chosen size (autotune only): while the population holds
   // fewer than 2 search-feasible individuals and no feasible solution, up to 2 * subpopSize individuals and a quarter
   // of the time limit, since the initial population is the main source of feasible material when the
   // search rarely produces any (rings with non-unit inflows, say)
   bool needsMoreInitial(int built) const;

   // The genetic search does not penalize crossings, which lets it move through crossing solutions to
   // better ones, but the solutions of the run (the best one and the pool) must not cross. An individual
   // of the search that breaks no other rule and is short enough to be such a solution therefore gets
   // its crossings removed by LocalSearch::repairCrossings, and the result joins the population (where it
   // gives crossing-free material to the crossover) and, through it, the solutions of the run.

   // Length below which a solution, or an individual whose repair is no shorter, may still be recorded:
   // the length of the longest member of a full pool, and at most 1% above the best solution
   double outputThreshold() const;

   // Whether indiv would be repaired by repairCrossings
   bool needsCrossingRepair(const Individual & indiv) const;

   // Records a linkBits hash as submitted to repairCrossings in this restart
   void recordCrossingRepair(uint64_t linkHash);

   // Repairs the crossings of indiv if needsCrossingRepair, and adds the result if feasible; returns
   // whether it is a new best solution of the run (as addIndividual)
   bool repairCrossings(const Individual & indiv);

   // Add an individual in the population (survivor selection is automatically triggered whenever the population reaches its maximum size)
   // A copy of a member of its subpopulation (same link bits) is not inserted, but still recorded as a solution of the run.
   // The genetic search ignores crossings: an individual goes to the feasible subpopulation if it breaks
   // no other rule, and it is recorded as a solution of the run (see offerOutput) only if it does not cross.
   // Returns TRUE if a new best solution of the run has been found, crossings allowed
   bool addIndividual (const Individual & indiv, bool updateFeasible);

   // Moving overload that transfers ownership of indiv's buffers without deep-copying.
   bool addIndividual (Individual && indiv, bool updateFeasible);

   // Cleans all solutions and the best solution of the current restart, without generating new ones
   void reset();

   // Adaptation of the penalty parameters
   void managePenalties();

   // Select an individual by binary tournament in the union of the feasible and infeasible subpopulations.
   const Individual & getBinaryTournament();

   // Accesses the best feasible individual
   const Individual * getBestFeasible();

   // Accesses the best infeasible individual
   const Individual * getBestInfeasible();

   // Accesses the best feasible solution (without crossings) found at all time
   const Individual * getBestFound();

   // Select the candidate to report, including one whose only violations are crossings.
   Individual * resultCandidate();

   // Accesses every feasible individual, ordered by increasing cost, the best one first. The
   // pointers are owned by the population and are invalidated by anything that changes it, on the
   // same terms as the accessors above.
   const SubPopulation & getFeasibleSubpop() const { return feasibleSubpop; }

   // Accesses every infeasible individual, ordered by increasing penalized cost. That cost depends
   // on the penalty weights in force when it was last computed, which managePenalties keeps
   // adapting, so it ranks these individuals against each other and means little on its own.
   const SubPopulation & getInfeasibleSubpop() const { return infeasibleSubpop; }

   // Accesses the pool of distinct feasible solutions, ordered by increasing length (the first has
   // the length of getBestFound, up to lengthEps). A solution may be dominated by at most
   // ap.poolMaxDominators other pool entries (0 keeps only undominated solutions). A
   // solution dominates another if it is no longer (up to lengthEps) and has no more blockage for every
   // root (for each root r, the sum over active inter-terminal links of blocked feeder-link terminals at r); of two
   // solutions equal in length and all roots' blockages, the earlier one dominates the later one. When
   // more than ap.poolSize solutions qualify, the longest ones are left out.
   // Blockage measures how much the inter-terminal links obstruct the feeder links' lines to the roots:
   // a longer solution is only worth keeping if it obstructs less, since obstructed feeder links need detours. Unlike getFeasibleSubpop, the pool keeps the solutions of
   // earlier restarts and those removed by survivor selection. It is only recorded and never read by
   // the search. The pointers are owned by the population and are invalidated by addIndividual (which
   // may evict a member) and by its destruction, but not by reset or restart.
   const std::vector < PoolRecord > & getFeasiblePool() const;

   // Prints population state
   void printState(int nIter, int nIterNoImprovement);

   // Distance measure between two individuals, used for diversity calculations
   double brokenPairsDistance(const Individual & indiv1, const Individual & indiv2) const;

   // Average diversity contribution of the members of pop (-1 if it has fewer than 2)
   double getDiversity(const SubPopulation & pop);

   // Average penalized cost of the members of pop (-1 if it has none)
   double getAverageCost(const SubPopulation & pop) const;

   // Constructor
   Population(Params & params, LocalSearch & localSearch);

   // Destructor
   ~Population();

   // Not copyable: the subpopulations own their individuals, which a copy would delete a second time
   Population(const Population &) = delete;
   Population & operator=(const Population &) = delete;
};

#endif
