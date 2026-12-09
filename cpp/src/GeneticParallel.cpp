// Genetic algorithm with several worker threads (out-of-order commit).
//
// The calling thread acts as the master: it is the only thread that reads or writes the population,
// and it never runs local searches. Workers pull jobs from a shared queue (crossing repairs
// prioritized at the front), run Split or SREX crossover followed by local search and optional
// infeasibility repair (or repairCrossings), and push finished jobs back to the master. The master
// commits each job as soon as it finishes, using the live population, penalties, output threshold,
// and crossing-repair cache. Each worker owns its own copy of Params, Split, and LocalSearch and
// draws from its own random stream seeded at startup.

#include "Genetic.h"
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <exception>
#include <iomanip>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace
{

using Clock = std::chrono::steady_clock;

uint64_t splitmix64(uint64_t x)
{
	x += 0x9E3779B97F4A7C15ULL;
	x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
	x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
	return x ^ (x >> 31);
}

// Seed of worker `stream` in the range accepted by std::minstd_rand
std::minstd_rand::result_type workerSeed(int seed, uint64_t stream)
{
	uint64_t hash = splitmix64(splitmix64((uint64_t)(uint32_t)seed) ^ stream);
	return (std::minstd_rand::result_type)(hash % 2147483646ULL + 1);
}

enum class JobKind { Random, Offspring, CrossingRepair };

struct Job
{
	// Written by the master before dispatch
	JobKind kind = JobKind::Random;
	int epoch = 0;
	Penalties penalties;
	Individual parent1;								// Offspring jobs only (chromR / chromRoot copied on dispatch)
	Individual parent2;

	// Written by the worker (for CrossingRepair, child holds the candidate repaired in place)
	Individual child;
	Individual repaired;							// Valid when hasRepaired
	bool hasRepaired = false;
	bool repairFeasible = false;
	std::exception_ptr error;

	explicit Job(const Individual & prototype)
		: parent1(prototype), parent2(prototype), child(prototype), repaired(prototype)
	{
		// Parents only hold compact non-empty routes copied on dispatch
		parent1.chromR.clear();
		parent2.chromR.clear();
		parent1.chromRoot.clear();
		parent2.chromRoot.clear();
	}
};

class WorkerPool
{
public:
	WorkerPool(const Params & params, int nbWorkers)
	{
		for (int w = 0; w < nbWorkers; w++)
		{
			workers.emplace_back(new Worker(params, workerSeed(params.ap.seed, (uint64_t)w + 1)));
			workers.back()->params.verbose = false;
		}
		try
		{
			for (auto & worker : workers)
			{
				Worker * myWorker = worker.get();
				worker->thread = std::thread([this, myWorker] { workerLoop(*myWorker); });
			}
		}
		catch (...)
		{
			stop();
			throw;
		}
	}

	~WorkerPool() { stop(); }

	void submit(Job * job, bool highPriority = false)
	{
		{
			std::lock_guard < std::mutex > lk(mu);
			if (highPriority) workQueue.push_front(job);
			else workQueue.push_back(job);
		}
		workCv.notify_one();
	}

	// Advances the active restart epoch and immediately reclaims any queued jobs from older epochs
	void setEpoch(int newEpoch, std::vector < Job * > & recycled)
	{
		currentEpoch.store(newEpoch, std::memory_order_release);
		std::lock_guard < std::mutex > lk(mu);
		std::deque < Job * > kept;
		for (Job * job : workQueue)
		{
			if (job->epoch == newEpoch) kept.push_back(job);
			else recycled.push_back(job);
		}
		workQueue.swap(kept);
	}

	// Pops all currently finished jobs, blocking until at least one arrives or deadline is reached
	bool takeDone(std::vector < Job * > & out, bool hasDeadline, Clock::time_point deadline)
	{
		std::unique_lock < std::mutex > lk(mu);
		if (doneQueue.empty())
		{
			if (hasDeadline)
			{
				if (!doneCv.wait_until(lk, deadline, [&] { return !doneQueue.empty(); }))
					return false;
			}
			else
				doneCv.wait(lk, [&] { return !doneQueue.empty(); });
		}
		out.swap(doneQueue);
		return true;
	}

	// Stops workers once they finish their current job, abandoning queued jobs not yet started
	void stop()
	{
		{
			std::lock_guard < std::mutex > lk(mu);
			stopping = true;
			workQueue.clear();
		}
		workCv.notify_all();
		for (auto & worker : workers)
			if (worker->thread.joinable()) worker->thread.join();
	}

private:
	struct Worker
	{
		Params params;
		Split split;
		LocalSearch localSearch;
		std::thread thread;
		Worker(const Params & params, std::minstd_rand::result_type rngSeed)
			: params(params), split(this->params), localSearch(this->params)
		{
			this->params.ran.seed(rngSeed);
		}
	};

	std::vector < std::unique_ptr < Worker > > workers;
	std::atomic < int > currentEpoch{0};
	std::mutex mu;
	std::condition_variable workCv;
	std::condition_variable doneCv;
	std::deque < Job * > workQueue;
	std::vector < Job * > doneQueue;
	bool stopping = false;

	void workerLoop(Worker & worker)
	{
		while (true)
		{
			Job * job = nullptr;
			{
				std::unique_lock < std::mutex > lk(mu);
				workCv.wait(lk, [&] { return stopping || !workQueue.empty(); });
				if (stopping) return;
				job = workQueue.front();
				workQueue.pop_front();
			}
			job->error = nullptr;
			try
			{
				run(worker, *job);
			}
			catch (...)
			{
				job->error = std::current_exception();
			}
			{
				std::lock_guard < std::mutex > lk(mu);
				const bool wasEmpty = doneQueue.empty();
				doneQueue.push_back(job);
				if (wasEmpty) doneCv.notify_one();
			}
		}
	}

	void run(Worker & worker, Job & job)
	{
		if (job.epoch != currentEpoch.load(std::memory_order_acquire)) return;
		Params & params = worker.params;
		params.penalties = job.penalties;

		if (job.kind == JobKind::CrossingRepair)
		{
			job.repairFeasible = worker.localSearch.repairCrossings(job.child);
			return;
		}

		if (job.kind == JobKind::Random)
			worker.split.generalSplit(job.child, params.maxGroups, params.ran, false);
		else
			Genetic::crossoverSREX(job.child, job.parent1, job.parent2, params);

		if (job.epoch != currentEpoch.load(std::memory_order_acquire)) return;
		worker.localSearch.run(job.child, job.penalties);

		job.hasRepaired = false;
		if (!job.child.eval.isSearchFeasible && params.ran() % 2 == 0) // Repair half of the solutions in case of infeasibility
		{
			if (job.epoch != currentEpoch.load(std::memory_order_acquire)) return;
			job.repaired = job.child;
			worker.localSearch.run(job.repaired, job.penalties.scaled(10.));
			job.hasRepaired = job.repaired.eval.isSearchFeasible;
		}
	}
};

} // namespace

void Genetic::runParallel()
{
	const int nbWorkers = params.ap.numThreads;
	const int maxInFlight = nbWorkers + std::max(2, nbWorkers / 2);
	const int populationTarget = 4 * params.ap.mu;
	const Clock::time_point startTime = Clock::now();
	const bool hasTimeLimit = params.ap.timeLimit > 0.;
	const Clock::time_point deadline = params.startWallTime
		+ std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(params.ap.timeLimit));

	auto isPopulationEmpty = [&] { return population.getBestFeasible() == NULL && population.getBestInfeasible() == NULL; };
	auto isTimeUp = [&] { return hasTimeLimit && params.elapsedSeconds() >= params.ap.timeLimit; };

	// Individuals given before the run count towards the initial population, as in generatePopulation()
	const int nbGiven = (int)(population.getFeasibleSubpop().size() + population.getInfeasibleSubpop().size());
	if (params.verbose)
	{
		params.log() << "----- BUILDING INITIAL POPULATION AND RUNNING THE GENETIC ALGORITHM WITH " << nbWorkers << " THREADS";
		if (nbGiven > 0) params.log() << ", STARTING FROM " << nbGiven << " GIVEN SOLUTIONS";
		params.log() << std::endl;
	}

	const Individual prototype(params);
	std::vector < std::unique_ptr < Job > > slotStorage;
	std::vector < Job * > freeSlots;
	for (int s = 0; s < maxInFlight; s++)
	{
		slotStorage.emplace_back(new Job(prototype));
		freeSlots.push_back(slotStorage.back().get());
	}
	WorkerPool pool(params, nbWorkers);

	std::deque < Individual > pendingRepairs;
	std::vector < Job * > doneBatch;
	int inFlight = 0;
	int inFlightRepairs = 0;
	int inFlightOffspring = 0;
	int epoch = 0;
	int nbRandomPending = std::max<int>(0, populationTarget - nbGiven);
	int nbIter = 0;
	int nbIterNoImprovement = 1;
	long nbDispatched = 0;
	long nbCommitted = 0;
	long nbDiscarded = 0;
	double waitingSeconds = 0.;

	auto copyParentCompact = [&](Individual & dst, const Individual & src) {
		const bool hasRB = params.d().hasRootBounds;
		int out = 0;
		for (int r = 0; r < (int)src.chromR.size(); r++)
		{
			if (src.chromR[r].empty()) continue;
			if (out == (int)dst.chromR.size()) dst.chromR.emplace_back();
			dst.chromR[out].assign(src.chromR[r].begin(), src.chromR[r].end());
			if (hasRB)
			{
				if (out == (int)dst.chromRoot.size()) dst.chromRoot.push_back(src.chromRoot[r]);
				else dst.chromRoot[out] = src.chromRoot[r];
			}
			out++;
		}
		for (int r = out; r < (int)dst.chromR.size(); r++)
			dst.chromR[r].clear();
	};

	auto dispatchOne = [&](Job * job, JobKind kind) {
		job->kind = kind;
		job->epoch = epoch;
		job->penalties = params.penalties;
		if (kind == JobKind::CrossingRepair)
		{
			job->child = std::move(pendingRepairs.front());
			pendingRepairs.pop_front();
			job->repairFeasible = false;
			inFlightRepairs++;
			inFlight++;
			nbDispatched++;
			pool.submit(job, true);
		}
		else if (kind == JobKind::Random)
		{
			nbRandomPending--;
			inFlight++;
			nbDispatched++;
			pool.submit(job, false);
		}
		else
		{
			const Individual & p1 = population.getBinaryTournament();
			const Individual & p2 = population.getBinaryTournament();
			copyParentCompact(job->parent1, p1);
			copyParentCompact(job->parent2, p2);
			inFlightOffspring++;
			inFlight++;
			nbDispatched++;
			pool.submit(job, false);
		}
	};

	while (true)
	{
		const bool isPopulationNonEmpty = !isPopulationEmpty();
		const bool timeUp = isTimeUp();
		if (isPopulationNonEmpty && timeUp) { termination = "time_limit"; break; }
		if (isPopulationNonEmpty && params.ap.maxIter > 0 && nbIter >= params.ap.maxIter) { termination = "iteration_limit"; break; }
		if (isPopulationNonEmpty && nbIterNoImprovement > params.ap.nbIterNoImprovement) { termination = "no_improvement"; break; }

		// Fill free slots: crossing repairs first, then initial random individuals, then offspring
		while (!freeSlots.empty())
		{
			if (!pendingRepairs.empty())
			{
				Job * job = freeSlots.back(); freeSlots.pop_back();
				dispatchOne(job, JobKind::CrossingRepair);
			}
			else if (nbRandomPending > 0)
			{
				if (timeUp && inFlight > 0) break;
				Job * job = freeSlots.back(); freeSlots.pop_back();
				dispatchOne(job, JobKind::Random);
			}
			// Each offspring in flight is an iteration once committed: never exceed the iteration budget
			else if (isPopulationNonEmpty && !timeUp
				&& (params.ap.maxIter == 0 || nbIter + inFlightOffspring < params.ap.maxIter))
			{
				Job * job = freeSlots.back(); freeSlots.pop_back();
				dispatchOne(job, JobKind::Offspring);
			}
			else
				break;
		}
		if (inFlight == 0) throw std::logic_error("No job in progress: this should not occur in the parallel HGS");

		const Clock::time_point waitStart = Clock::now();
		doneBatch.clear();
		const bool got = pool.takeDone(doneBatch, hasTimeLimit && isPopulationNonEmpty, deadline);
		waitingSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count();
		if (!got) { termination = "time_limit"; break; }

		for (Job * job : doneBatch)
		{
			inFlight--;
			if (job->kind == JobKind::CrossingRepair) inFlightRepairs--;
			if (job->kind == JobKind::Offspring) inFlightOffspring--;
			if (job->error) std::rethrow_exception(job->error);

			if (job->epoch != epoch)
			{
				nbDiscarded++;
				freeSlots.push_back(job);
				continue;
			}

			nbCommitted++;
			if (job->kind == JobKind::CrossingRepair)
			{
				if (job->repairFeasible)
				{
					job->child.eval.penalizedCost = job->child.eval.penalized(params.penalties);
					if (population.addIndividual(std::move(job->child), false))
						nbIterNoImprovement = 1;
				}
				freeSlots.push_back(job);
				continue;
			}

			// The penalties may have changed since the dispatch
			for (Individual * indiv : {&job->child, &job->repaired})
				indiv->eval.penalizedCost = indiv->eval.penalized(params.penalties);
			if (job->kind == JobKind::Offspring) population.iterInRestart++;
			const Individual & candidate = job->hasRepaired ? job->repaired : job->child;
			if (population.needsCrossingRepair(candidate))
			{
				population.recordCrossingRepair(candidate.linkBits.hash);
				pendingRepairs.push_back(candidate);
			}
			bool isNewBest = population.addIndividual(std::move(job->child), true);
			if (job->hasRepaired) isNewBest = (population.addIndividual(std::move(job->repaired), false) || isNewBest);

			if (job->kind == JobKind::Offspring)
			{
				if (isNewBest) nbIterNoImprovement = 1;
				else nbIterNoImprovement++;

				if (nbIter % params.ap.nbIterPenaltyManagement == 0) population.managePenalties();
				if (nbIter % params.ap.nbIterTraces == 0) population.printState(nbIter, nbIterNoImprovement);

				if (nbIterNoImprovement > params.ap.nbIterNoImprovement
					&& (params.ap.maxRestarts < 0 || population.nbRestarts < params.ap.maxRestarts)
					&& (params.ap.maxIter == 0 || nbIter + 1 < params.ap.maxIter))
				{
					population.nbRestarts++;
					population.iterInRestart = 0;
					population.reset();
					pendingRepairs.clear();
					epoch++;
					std::vector < Job * > recycled;
					pool.setEpoch(epoch, recycled);
					for (Job * r : recycled)
					{
						inFlight--;
						if (r->kind == JobKind::CrossingRepair) inFlightRepairs--;
						if (r->kind == JobKind::Offspring) inFlightOffspring--;
						nbDiscarded++;
						freeSlots.push_back(r);
					}
					nbRandomPending = populationTarget;
					nbIterNoImprovement = 1;
				}
				nbIter++;
			}
			freeSlots.push_back(job);
		}
	}

	// On iteration/stagnation stop, finish any queued or in-flight crossing repairs of the current epoch
	if (termination != "time_limit")
	{
		while (inFlightRepairs > 0 || !pendingRepairs.empty())
		{
			while (!pendingRepairs.empty() && !freeSlots.empty())
			{
				Job * job = freeSlots.back(); freeSlots.pop_back();
				dispatchOne(job, JobKind::CrossingRepair);
			}
			doneBatch.clear();
			const Clock::time_point waitStart = Clock::now();
			pool.takeDone(doneBatch, false, deadline);
			waitingSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count();
			for (Job * job : doneBatch)
			{
				inFlight--;
				if (job->kind == JobKind::CrossingRepair) inFlightRepairs--;
				if (job->kind == JobKind::Offspring) inFlightOffspring--;
				if (job->error) std::rethrow_exception(job->error);
				if (job->epoch == epoch && job->kind == JobKind::CrossingRepair && job->repairFeasible)
				{
					job->child.eval.penalizedCost = job->child.eval.penalized(params.penalties);
					population.addIndividual(std::move(job->child), false);
				}
				freeSlots.push_back(job);
			}
		}
	}
	pool.stop();
	nbIterations = nbIter;

	if (params.verbose)
	{
		const double totalSeconds = std::chrono::duration<double>(Clock::now() - startTime).count();
		params.log() << "----- GENETIC ALGORITHM FINISHED AFTER " << nbIter << " ITERATIONS. TIME SPENT: " << params.elapsedSeconds() << std::endl;
		params.log() << "----- PARALLEL STATS | threads " << nbWorkers << " slots " << maxInFlight
			<< " | jobs dispatched " << nbDispatched << " committed " << nbCommitted << " discarded " << nbDiscarded << " abandoned " << inFlight
			<< " | restarts " << population.nbRestarts
			<< " | master busy " << std::fixed << std::setprecision(3) << 1. - waitingSeconds / totalSeconds << std::defaultfloat << std::endl;
	}
}
