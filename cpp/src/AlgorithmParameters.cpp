//
// Created by chkwon on 3/23/22.
//

#include "AlgorithmParameters.h"

AlgorithmParameters default_algorithm_parameters() {
	AlgorithmParameters ap{};

	ap.mu = 25;
	ap.lambda = 40;
	ap.nbElite = 4;
	ap.nbClose = 5;

	ap.nbIterPenaltyManagement = 100;
	ap.targetFeasible = 0.2;
	ap.penaltyDecrease = 0.85;
	ap.penaltyIncrease = 1.2;

	ap.seed = 0;
	ap.nbIterNoImprovement = 20000;
	ap.minRelImprovement = 1e-12;
	ap.maxRestarts = -1;
	ap.maxIter = 0;
	ap.nbIterTraces = 500;
	ap.timeLimit = 0;
	ap.useSwapStar = 1;
	ap.numThreads = 1;
	ap.poolSize = 65;
	ap.poolMaxDominators = 2;
	ap.autotune = 1;

	return ap;
}
