//
// Created by chkwon on 3/23/22.
//

#ifndef ALGORITHMPARAMETERS_H
#define ALGORITHMPARAMETERS_H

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
	int nbIterNoImprovement = 20000;// Consecutive iterations without improvement before restarting or stopping
	double minRelImprovement = 1e-12;// Minimum relative cost improvement required to reset the no-improvement counter (in [0, 1))
	int maxRestarts = -1;			// Maximum population restarts on stagnation (-1 = unlimited, 0 = stop on first stagnation)
	int maxIter = 0;				// Total iteration limit across restarts (0 = inactive)
	int nbIterTraces = 500;			// Number of iterations between traces display during HGS execution
	double timeLimit = 0.;			// Limit on the active solve time in seconds: its CPU time plus the time its threads wait for each other, which matches the wall-clock time on an idle machine (see Params::activeSeconds); 0 = inactive
	int useSwapStar = 1;			// Use SWAP* local search or not
	int numThreads = 1;				// Number of threads breeding and improving offspring (1 = all in the calling thread)
	int poolSize = 65;				// Maximum number of solutions in the pool of feasible solutions (see Population::getFeasiblePool)
	int poolMaxDominators = 2;		// Maximum number of other pool entries that may dominate a solution in length and per-root blockage
	int autotune = 1;				// Size the population for the budget (see Population::decideTuning): 0 keeps mu, lambda and 4 * mu initial individuals
};

inline AlgorithmParameters default_algorithm_parameters() { return {}; }

#endif //ALGORITHMPARAMETERS_H
