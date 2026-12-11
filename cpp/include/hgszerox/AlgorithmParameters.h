//
// Created by chkwon on 3/23/22.
//

#ifndef ALGORITHMPARAMETERS_H
#define ALGORITHMPARAMETERS_H

struct AlgorithmParameters {
	int mu;					// Minimum population size
	int lambda;				// Number of solutions created before reaching the maximum population size (i.e., generation size)
	int nbElite;			// Number of elite individuals
	int nbClose;			// Number of closest solutions/individuals considered when calculating diversity contribution

	int nbIterPenaltyManagement;  // Number of iterations between penalty updates
	double targetFeasible;	      // Reference proportion for the number of feasible individuals, used for the adaptation of the penalty parameters
	double penaltyDecrease;	      // Multiplier used to decrease penalty parameters if there are sufficient feasible individuals
	double penaltyIncrease;	      // Multiplier used to increase penalty parameters if there are insufficient feasible individuals

	int seed;				// Random seed. Default value: 0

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
	int nbIterNoImprovement;// Consecutive iterations without improvement before restarting or stopping. Default value: 20,000
	double minRelImprovement;// Minimum relative cost improvement required to reset the no-improvement counter (in [0, 1)). Default value: 1e-12
	int maxRestarts;		// Maximum population restarts on stagnation (-1 = unlimited, 0 = stop on first stagnation). Default value: -1
	int maxIter;			// Total iteration limit across restarts. Default value: 0 (i.e., inactive)
	int nbIterTraces;       // Number of iterations between traces display during HGS execution
	double timeLimit;		// Limit on the active solve time in seconds: its CPU time plus the time its threads wait for each other, which matches the wall-clock time on an idle machine (see Params::activeSeconds). Default value: 0 (i.e., inactive)
	int useSwapStar;		// Use SWAP* local search or not. Default value: 1
	int numThreads;			// Number of worker threads breeding and improving offspring. Default value: 1 (the serial algorithm)
	int poolSize;			// Maximum number of solutions in the pool of feasible solutions (see Population::getFeasiblePool). Default value: 65
	int poolMaxDominators;	// Maximum number of other pool entries that may dominate a solution in length and per-root blockage. Default value: 2
	int autotune;			// Size the population for the budget (see Population::decideTuning): 0 keeps mu, lambda and 4 * mu initial individuals. Default value: 1
};

AlgorithmParameters default_algorithm_parameters();

#endif //ALGORITHMPARAMETERS_H
