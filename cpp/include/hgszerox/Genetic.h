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

#ifndef GENETIC_H
#define GENETIC_H

#include "Population.h"

struct SREXScratch
{
	std::vector<int> routesA, routesB;
	std::vector<uint8_t> inSA, inSB, termInSA, termInSB, visited;
	std::vector<int> unvisited;
	std::vector<double> candLoad, candFeeder;
	RootLoads rootLoads;
	std::vector<std::vector<int>> cand[2];
	std::vector<RootPair> candRoot[2];
	std::vector<char> candOrigin[2];
};

class Genetic
{
public:

	Params & params;				// Problem parameters
	std::string termination = "no_improvement";
	int nbIterations = 0;			// Iterations performed across all restarts (restarts are counted by population.nbRestarts)
	double activeTime = 0.;			// Active solve time of the run when it ended (see Params::activeSeconds)
	LocalSearch localSearch;		// Local Search structure
	Split split;					// Split algorithm (pricing groups as localSearch does)
	Population population;			// Population (public for now to give access to the solutions, but should be be improved later on)
	Individual offspring;			// First individual to be used as input for the crossover
	SREXScratch srexScratch;		// Reusable buffers for crossoverSREX

	// Selective Route Exchange (SREX) crossover operating directly on route sets:
	// Nagata & Kobayashi (2010), PPSN XI; Wouda, Lan & Kool (2024), INFORMS Journal on Computing (PyVRP).
	static void crossoverSREX(Individual & result, const Individual & parent1, const Individual & parent2, Params & params, Pricing & pricing, SREXScratch & scratch);

    // Run the genetic algorithm until timeLimit, maxIter, or stagnation after maxRestarts restarts (see AlgorithmParameters)
    void run() ;

private:

	// Updates stagnation tracking, penalty/trace cadence, and returns whether a restart should occur
	bool finishIteration(int nbIter, int & nbIterNoImprovement, bool isNewBest);
	void logFinished(int nbIter) const;

	// The genetic algorithm with params.ap.numThreads worker threads (see GeneticParallel.cpp)
	void runParallel();

public:

	// Constructor
	Genetic(Params & params);
};

#endif
