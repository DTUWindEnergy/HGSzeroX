//
// Created by chkwon on 3/23/22.
//

#ifndef ALGORITHMPARAMETERS_H
#define ALGORITHMPARAMETERS_H

struct AlgorithmParameters {
	int nbGranular;			// Granular search parameter, limits the number of moves in the RI local search
	int mu;					// Minimum population size
	int lambda;				// Number of solutions created before reaching the maximum population size (i.e., generation size)
	int nbElite;			// Number of elite individuals
	int nbClose;			// Number of closest solutions/individuals considered when calculating diversity contribution

	int nbIterPenaltyManagement;  // Number of iterations between penalty updates
	double targetFeasible;	      // Reference proportion for the number of feasible individuals, used for the adaptation of the penalty parameters
	double penaltyDecrease;	      // Multiplier used to decrease penalty parameters if there are sufficient feasible individuals
	double penaltyIncrease;	      // Multiplier used to increase penalty parameters if there are insufficient feasible individuals

	int seed;				// Random seed. Default value: 0
	int nbIter;				// Nb iterations without improvement until termination (or restart if a time limit is specified). Default value: 20,000 iterations
	int nbIterTraces;       // Number of iterations between traces display during HGS execution
	double timeLimit;		// CPU time limit until termination in seconds. Default value: 0 (i.e., inactive)
	int useSwapStar;		// Use SWAP* local search or not. Default value: 1
	int numThreads;			// Number of worker threads breeding and improving offspring. Default value: 1 (the serial algorithm). Above 1, the time limit is measured in wall-clock time instead of CPU time
	int window;				// Number of offspring in progress at once when numThreads > 1 (raised to numThreads if smaller). For a given seed, the result depends on the window but not on numThreads. Default value: 16
	int poolSize;			// Maximum number of solutions in the pool of feasible solutions (see Population::getFeasiblePool). Default value: 65
	int poolDepth;			// Number of solutions that must dominate a solution in length and blockage to keep it out of the pool: 1 keeps only the Pareto front. Default value: 3
};

AlgorithmParameters default_algorithm_parameters();

#endif //ALGORITHMPARAMETERS_H
