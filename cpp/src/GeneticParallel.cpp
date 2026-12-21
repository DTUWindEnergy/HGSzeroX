// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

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
#include <format>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <utility>

namespace
{

using Clock = std::chrono::steady_clock;

#ifdef _WIN32
// Interval at which threadCpuSeconds() advances on Windows, in seconds: longer than most jobs
constexpr double kCpuClockTick = 1. / 64.;
#endif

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
	double cpuSeconds = 0.;							// CPU time the worker spent on the job
#ifdef _WIN32
	double wallSeconds = 0.;						// Wall-clock time the worker spent on the job
#endif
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
	// Runs the jobs on nWorkers threads, or, when runsInline, on a single worker in the calling thread as
	// they are submitted
	WorkerPool(const WorkerPool &) = delete;
	WorkerPool & operator=(const WorkerPool &) = delete;
	WorkerPool(const Params & params, int nWorkers, bool runsInline) : runsInline(runsInline)
	{
		for (int w = 0; w < nWorkers; w++)
		{
			workers.push_back(std::make_unique<Worker>(params, workerSeed(params.ap.seed, (uint64_t)w + 1)));
			workers.back()->params.verbose = false;
		}
		if (runsInline) return;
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

	// Active solve time of the workers (see Params::activeSeconds), summed: each publishes its CPU time and its
	// waits for jobs, from its start, when it takes a job and when it finishes one
	double activeSeconds() const
	{
		double sum = 0.;
		for (const auto & worker : workers) sum += worker->activeSeconds.load(std::memory_order_relaxed);
		return sum;
	}

	void submit(Job * job, bool highPriority = false)
	{
		if (runsInline)
		{
			execute(*workers.front(), *job);
			markDone(job);
			return;
		}
		{
			std::scoped_lock lk(mu);
			if (highPriority) workQueue.push_front(job);
			else workQueue.push_back(job);
		}
		workCv.notify_one();
	}

	// Advances the active restart epoch and immediately reclaims any queued jobs from older epochs
	void setEpoch(int newEpoch, std::vector < Job * > & recycled)
	{
		currentEpoch.store(newEpoch, std::memory_order_release);
		std::scoped_lock lk(mu);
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
			std::scoped_lock lk(mu);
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
		LocalSearch localSearch;
		Split split;
		SREXScratch srexScratch;
		std::thread thread;
		std::atomic < double > activeSeconds{0.};
		Worker(Params params, std::minstd_rand::result_type rngSeed)
			: params(std::move(params)), localSearch(this->params), split(this->params, localSearch.pricing)
		{
			this->params.ran.seed(rngSeed);
		}
	};

	const bool runsInline;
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
		const double cpuStart = threadCpuSeconds();
		double waited = 0.;
		while (true)
		{
			Job * job = nullptr;
			{
				std::unique_lock < std::mutex > lk(mu);
				if (!stopping && workQueue.empty())
				{
					const Clock::time_point waitStart = Clock::now();
					workCv.wait(lk, [&] { return stopping || !workQueue.empty(); });
					waited += std::chrono::duration<double>(Clock::now() - waitStart).count();
				}
				if (stopping) return;
				job = workQueue.front();
				workQueue.pop_front();
			}
			worker.activeSeconds.store(threadCpuSeconds() - cpuStart + waited, std::memory_order_relaxed);
			execute(worker, *job);
			worker.activeSeconds.store(threadCpuSeconds() - cpuStart + waited, std::memory_order_relaxed);
			markDone(job);
		}
	}

	// Runs job on worker, keeping its error if any and its CPU time
	void execute(Worker & worker, Job & job)
	{
		const double cpuBefore = threadCpuSeconds();
#ifdef _WIN32
		const Clock::time_point wallBefore = Clock::now();
#endif
		job.error = nullptr;
		try
		{
			run(worker, job);
		}
		catch (...)
		{
			job.error = std::current_exception();
		}
		job.cpuSeconds = threadCpuSeconds() - cpuBefore;
#ifdef _WIN32
		job.wallSeconds = std::chrono::duration<double>(Clock::now() - wallBefore).count();
#endif
	}

	void markDone(Job * job)
	{
		std::scoped_lock lk(mu);
		const bool wasEmpty = doneQueue.empty();
		doneQueue.push_back(job);
		if (wasEmpty) doneCv.notify_one();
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
			Genetic::crossoverSREX(job.child, job.parent1, job.parent2, params, worker.localSearch.pricing, worker.srexScratch);

		if (job.epoch != currentEpoch.load(std::memory_order_acquire)) return;
		worker.localSearch.run(job.child, job.penalties);

		job.hasRepaired = false;
		if (!job.child.eval.isSearchFeasible && params.ran() % 2 == 0) // Repair half of the solutions in case of infeasibility
		{
			if (job.epoch != currentEpoch.load(std::memory_order_acquire)) return;
			job.repaired = job.child;
			job.hasRepaired = worker.localSearch.repairInfeasible(job.repaired, params.infeasibleRepairPenalties(job.penalties));
		}
	}
};

} // namespace

void Genetic::search()
{
	// A single thread runs each job as it is dispatched, one at a time, so that every offspring comes from the
	// population that the previous one entered. Worker threads keep one job queued per worker: the workers
	// finish jobs at a rate proportional to their number, and the queue must last until the master, which may
	// be busy committing or asleep, refills it; with fewer, the workers of short jobs wait for work
	const int nWorkers = params.ap.nThreads;
	const bool runsInline = nWorkers == 1;
	const int maxInFlight = runsInline ? 1 : 2 * nWorkers;
	const Clock::time_point startTime = Clock::now();
	const bool hasTimeLimit = params.ap.timeLimit > 0.;

	// Individuals given before the run count towards the initial population, displacing random ones
	const int nGiven = (int)(population.getFeasibleSubpop().size() + population.getInfeasibleSubpop().size());
	if (params.verbose)
	{
		params.log() << "----- BUILDING INITIAL POPULATION AND RUNNING THE GENETIC ALGORITHM WITH " << nWorkers << " THREADS";
		if (nGiven > 0) params.log() << ", STARTING FROM " << nGiven << " GIVEN SOLUTIONS";
		params.log() << std::endl;
	}

	const Individual prototype(params);
	std::vector < std::unique_ptr < Job > > slotStorage;
	std::vector < Job * > freeSlots;
	for (int s = 0; s < maxInFlight; s++)
	{
		slotStorage.push_back(std::make_unique<Job>(prototype));
		freeSlots.push_back(slotStorage.back().get());
	}
	WorkerPool pool(params, nWorkers, runsInline);

	// The active solve time (see Params::activeSeconds): with worker threads, the master's CPU time and waits for
	// the workers, and those of the workers, averaged over the nWorkers + 1 threads; inline, the CPU time of
	// the thread, which runs everything
	double waitingSeconds = 0.;
	if (!runsInline)
		params.parallelClock = [&] { return (threadCpuSeconds() - params.cpuStart + waitingSeconds + pool.activeSeconds()) / (nWorkers + 1); };
	// NOLINTNEXTLINE(cppcoreguidelines-special-member-functions): a scope guard, never copied or moved
	struct ClockReset { Params & params; ~ClockReset() { params.parallelClock = nullptr; } } clockReset{params};

	// Autotune decides after the first probeSize() individuals, unless the budget is a number of iterations only
	if (population.initialTarget() < 0 && (!params.ap.autotune || params.ap.timeLimit <= 0. || nGiven >= population.probeSize()))
		population.applyTuning(Autotune::decide(params, 0., nGiven, 0.));
	auto initialGoal = [&] { return population.initialTarget() >= 0 ? population.initialTarget() : population.probeSize(); };
	int nGivenInEpoch = nGiven;	// Given solutions in the population of the current epoch (none after a restart)
	int nRandomDispatched = 0;		// Initial individuals dispatched in the current epoch
	int nRandomCommitted = 0;		// Initial individuals committed before autotune decides, and their CPU time
	double probeSeconds = 0.;
#ifdef _WIN32
	double probeWallSeconds = 0.;
#endif
	bool isGeneticStarted = false;	// Whether an offspring has been dispatched in the current epoch

	std::deque < Individual > pendingRepairs;
	std::vector < Job * > doneBatch;
	int inFlight = 0;
	int inFlightByKind[3] = {0, 0, 0};
	auto inFlightOf = [&](JobKind kind) -> int & { return inFlightByKind[int(kind)]; };
	int epoch = 0;
	int nRandomPending = std::max<int>(0, initialGoal() - nGiven);
	int nIter = 0;
	int nIterNoImprovement = 1;
	long nDispatched = 0;
	long nCommitted = 0;
	long nDiscarded = 0;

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

	auto dispatchOne = [&](JobKind kind) {
		Job * job = freeSlots.back();
		freeSlots.pop_back();
		job->kind = kind;
		job->epoch = epoch;
		job->penalties = params.penalties;
		if (kind == JobKind::CrossingRepair)
		{
			job->child = std::move(pendingRepairs.front());
			pendingRepairs.pop_front();
			job->repairFeasible = false;
		}
		else if (kind == JobKind::Random)
		{
			nRandomPending--;
			nRandomDispatched++;
		}
		else
		{
			copyParentCompact(job->parent1, population.getBinaryTournament());
			copyParentCompact(job->parent2, population.getBinaryTournament());
			isGeneticStarted = true;
		}
		inFlightOf(kind)++;
		inFlight++;
		nDispatched++;
		pool.submit(job, kind == JobKind::CrossingRepair);
	};

	auto finishJob = [&](Job * job) {
		inFlight--;
		inFlightOf(job->kind)--;
	};

	auto commitRepair = [&](Job * job) -> bool {
		if (!job->repairFeasible) return false;
		job->child.eval.penalizedCost = job->child.eval.penalized(params.penalties);
		return population.addIndividual(std::move(job->child), false);
	};

	while (true)
	{
		const bool isPopulationNonEmpty = population.getBestFeasible() != nullptr || population.getBestInfeasible() != nullptr;
		const bool timeUp = params.isTimeUp();
		if (isPopulationNonEmpty && timeUp) { termination = "time_limit"; break; }
		if (isPopulationNonEmpty && params.ap.maxIter > 0 && nIter >= params.ap.maxIter) { termination = "iteration_limit"; break; }
		if (isPopulationNonEmpty && nIterNoImprovement > params.ap.nIterNoImprovement) { termination = "no_improvement"; break; }

		// Fill free slots: crossing repairs first, then initial random individuals, then offspring
		while (!freeSlots.empty())
		{
			if (!pendingRepairs.empty())
				dispatchOne(JobKind::CrossingRepair);
			else if (nRandomPending > 0)
			{
				if (timeUp && inFlight > 0) break;
				dispatchOne(JobKind::Random);
			}
			// The feasibility guard (see Population::needsMoreInitial) judges the population once its initial
			// individuals are back, and builds more, up to one per worker at a time, before the genetic search starts
			else if (!isGeneticStarted && !timeUp && population.initialTarget() >= 0
				&& population.needsMoreInitial(nGivenInEpoch + nRandomDispatched))
			{
				if (inFlightOf(JobKind::Random) >= nWorkers) break;
				nRandomPending = 1;
				dispatchOne(JobKind::Random);
			}
			// Each offspring in flight is an iteration once committed: never exceed the iteration budget
			else if (isPopulationNonEmpty && !timeUp
				&& (params.ap.maxIter == 0 || nIter + inFlightOf(JobKind::Offspring) < params.ap.maxIter))
				dispatchOne(JobKind::Offspring);
			else
				break;
		}
		if (inFlight == 0) throw std::logic_error("No job in progress: this should not occur in the parallel HGS");

		// Wake up when the active solve time would reach the limit on an idle machine; under load it has not yet, and
		// the loop waits again
		const Clock::time_point waitStart = Clock::now();
		const bool isTimed = hasTimeLimit && isPopulationNonEmpty;
		const Clock::time_point deadline = waitStart + std::chrono::duration_cast<Clock::duration>(
			std::chrono::duration<double>(isTimed ? std::max(0., params.ap.timeLimit - params.activeSeconds()) : 0.));
		doneBatch.clear();
		const bool got = pool.takeDone(doneBatch, isTimed, deadline);
		waitingSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count();
		if (!got) continue;

		for (Job * job : doneBatch)
		{
			finishJob(job);
			if (job->error) std::rethrow_exception(job->error);

			if (job->epoch != epoch)
			{
				nDiscarded++;
				freeSlots.push_back(job);
				continue;
			}

			nCommitted++;
			if (job->kind == JobKind::CrossingRepair)
			{
				if (commitRepair(job)) nIterNoImprovement = 1;
				freeSlots.push_back(job);
				continue;
			}

			// The penalties may have changed since the dispatch
			job->child.eval.penalizedCost = job->child.eval.penalized(params.penalties);
			if (job->hasRepaired) job->repaired.eval.penalizedCost = job->repaired.eval.penalized(params.penalties);
			const Individual & candidate = job->hasRepaired ? job->repaired : job->child;
			if (population.needsCrossingRepair(candidate))
			{
				population.recordCrossingRepair(candidate.linkBits.hash);
				pendingRepairs.push_back(candidate);
			}
			if (job->kind == JobKind::Offspring) population.iterInRestart++;
			bool isNewBest = population.addIndividual(std::move(job->child), true);
			if (job->hasRepaired) isNewBest = (population.addIndividual(std::move(job->repaired), false) || isNewBest);

			// Autotune decides from the CPU time of the first probeSize() initial individuals
			if (job->kind == JobKind::Random && population.initialTarget() < 0)
			{
				nRandomCommitted++;
				probeSeconds += job->cpuSeconds;
#ifdef _WIN32
				probeWallSeconds += job->wallSeconds;
#endif
				if (nGiven + nRandomCommitted >= population.probeSize())
				{
#ifdef _WIN32
					// The CPU clock may not have advanced at all: take the wall-clock time, but at most a tick above the
					// CPU time, as it includes the time that other threads kept the worker off its core
					probeSeconds = std::min(probeWallSeconds, probeSeconds + kCpuClockTick);
#endif
					population.applyTuning(Autotune::decide(params, probeSeconds / nRandomCommitted, nGiven + nRandomCommitted,
						(params.ap.timeLimit - params.activeSeconds()) * nWorkers));
					nRandomPending = std::max(0, population.initialTarget() - nGiven - nRandomDispatched);
				}
			}

			if (job->kind == JobKind::Offspring)
			{
				if (finishIteration(nIter, nIterNoImprovement, isNewBest))
				{
					population.nRestarts++;
					population.iterInRestart = 0;
					population.reset();
					pendingRepairs.clear();
					epoch++;
					std::vector < Job * > recycled;
					pool.setEpoch(epoch, recycled);
					for (Job * r : recycled)
					{
						finishJob(r);
						nDiscarded++;
						freeSlots.push_back(r);
					}
					nRandomPending = initialGoal();
					nGivenInEpoch = 0;
					nRandomDispatched = 0;
					isGeneticStarted = false;
					nIterNoImprovement = 1;
				}
				nIter++;
			}
			freeSlots.push_back(job);
		}
	}

	// On iteration/stagnation stop, finish any queued or in-flight crossing repairs of the current epoch
	if (termination != "time_limit")
	{
		while (inFlightOf(JobKind::CrossingRepair) > 0 || !pendingRepairs.empty())
		{
			while (!pendingRepairs.empty() && !freeSlots.empty())
				dispatchOne(JobKind::CrossingRepair);
			doneBatch.clear();
			const Clock::time_point waitStart = Clock::now();
			pool.takeDone(doneBatch, false, Clock::now());
			waitingSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count();
			for (Job * job : doneBatch)
			{
				finishJob(job);
				if (job->error) std::rethrow_exception(job->error);
				if (job->epoch == epoch && job->kind == JobKind::CrossingRepair)
					commitRepair(job);
				freeSlots.push_back(job);
			}
		}
	}
	pool.stop();
	nIterations = nIter;
	activeTime = params.activeSeconds();
	if (population.initialTarget() < 0) population.applyTuning(Autotune::decide(params, 0., 0, 0.));

	if (params.verbose)
	{
		const double totalSeconds = std::chrono::duration<double>(Clock::now() - startTime).count();
		logFinished(nIter);
		params.log() << std::format("----- PARALLEL STATS | threads {} slots {} | jobs dispatched {} committed {} discarded {} abandoned {}"
			" | restarts {} | master busy {:.3f}", nWorkers, maxInFlight, nDispatched, nCommitted, nDiscarded, inFlight,
			population.nRestarts, 1. - waitingSeconds / totalSeconds) << std::endl;
	}
}
