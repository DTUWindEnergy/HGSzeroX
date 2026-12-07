//
// Created by chkwon on 3/23/22.
//

#include "AlgorithmParameters.h"

AlgorithmParameters default_algorithm_parameters() {
	AlgorithmParameters ap{};

	ap.nbGranular = 20;
	ap.mu = 25;
	ap.lambda = 40;
	ap.nbElite = 4;
	ap.nbClose = 5;

	ap.nbIterPenaltyManagement = 100;
	ap.targetFeasible = 0.2;
	ap.penaltyDecrease = 0.85;
	ap.penaltyIncrease = 1.2;

	ap.seed = 0;
	ap.nbIter = 20000;
	ap.nbIterTraces = 500;
	ap.timeLimit = 0;
	ap.useSwapStar = 1;
	ap.numThreads = 1;
	ap.window = 16;
	ap.poolSize = 65;
	ap.poolDepth = 3;

	return ap;
}
