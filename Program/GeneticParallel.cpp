// Genetic algorithm with several worker threads.
//
// The calling thread acts as the master: it is the only thread that reads or writes the population,
// and it never runs local searches. Each job builds one individual: a random one while the initial
// population is filled, an offspring afterwards (OX crossover of two parents chosen by the master,
// then Split, local search, the optional repair, and the broken-pairs distances to the members of
// the population at dispatch). Worker threads run the jobs, each with its own copy of Params, Split
// and LocalSearch.
//
// Jobs carry consecutive indices. Job j is dispatched once job j - window has been committed, and jobs
// are committed in index order, so job j always starts from the population as it stands after the
// commit of job j - window. Each job draws from its own random stream, derived from the seed and j,
// and starts from a canonical LocalSearch state. The result therefore depends on the seed and the
// window but not on the number of threads or on their timing, except through the time limit.
//
// Compared with the serial loop, a job cannot use the window - 1 individuals dispatched just before
// it, it uses the penalties in force at its dispatch, and jobs still in progress at a restart are
// discarded when their turn to be committed comes.

#include "Genetic.h"
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <exception>
#include <functional>
#include <iomanip>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>

#if defined(__x86_64__) || defined(__i386__) || defined(_M_X64) || defined(_M_IX86)
#include <immintrin.h>
static inline void cpuRelax() { _mm_pause(); }
#elif defined(_M_ARM64)
#include <intrin.h>
static inline void cpuRelax() { __yield(); }
#elif defined(__aarch64__) || defined(__arm__)
static inline void cpuRelax() { asm volatile("yield"); }
#else
static inline void cpuRelax() {}
#endif

namespace
{

using Clock = std::chrono::steady_clock;
using DistanceList = std::vector < std::pair < const Individual *, double > >;

// How long a thread polls for work or for a finished job before blocking. Jobs last a fraction of a
// millisecond, which is comparable to the latency of waking a blocked thread.
constexpr std::chrono::microseconds SPIN_DURATION(50);

uint64_t splitmix64(uint64_t x)
{
	x += 0x9E3779B97F4A7C15ULL;
	x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
	x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
	return x ^ (x >> 31);
}

// Seed of the random stream number `stream` of a run, in the range accepted by std::minstd_rand
std::minstd_rand::result_type streamSeed(int seed, uint64_t stream)
{
	uint64_t hash = splitmix64(splitmix64((uint64_t)(uint32_t)seed) ^ stream);
	return (std::minstd_rand::result_type)(hash % 2147483646ULL + 1);
}

// Wakes threads waiting for a condition on atomic variables. A waiter polls briefly before blocking,
// and a notifier takes the mutex only when some thread is blocked.
class Event
{
public:
	void notifyAll()
	{
		if (nbSleepers.load() > 0)
		{
			std::lock_guard < std::mutex > lock(mutex);
			condition.notify_all();
		}
	}

	template < class Predicate >
	void wait(Predicate isReady)
	{
		if (isReady()) return;
		const Clock::time_point spinEnd = Clock::now() + SPIN_DURATION;
		for (unsigned k = 1; ; k++)
		{
			cpuRelax();
			if (isReady()) return;
			if ((k & 63) == 0 && Clock::now() >= spinEnd) break;
		}
		// The waiter registers before checking the condition under the lock, and the notifier changes
		// the condition before reading nbSleepers (both sequentially consistent), so a notification
		// cannot fall between the check and the sleep
		std::unique_lock < std::mutex > lock(mutex);
		nbSleepers.fetch_add(1);
		condition.wait(lock, isReady);
		nbSleepers.fetch_sub(1);
	}

private:
	std::mutex mutex;
	std::condition_variable condition;
	std::atomic < int > nbSleepers{0};
};

enum class JobKind { Random, Offspring };

struct Job
{
	// Written by the master before dispatch
	JobKind kind = JobKind::Random;
	int epoch = 0;									// Restart count at dispatch
	Penalties penalties;
	const Individual * parent1 = NULL;				// Offspring jobs only
	const Individual * parent2 = NULL;
	std::vector < const Individual * > feasibleMembers;		// Population at dispatch
	std::vector < const Individual * > infeasibleMembers;

	double outputThreshold = 1.e30;					// Population::outputThreshold at dispatch
	std::shared_ptr < const std::vector < uint64_t > > repairedCrossingHashes; // Snapshot at dispatch

	// Written by the worker
	Individual child;
	Individual repaired;							// Valid when hasRepaired
	bool hasRepaired = false;
	Individual crossingFree;						// Repair of the crossings of the child or of its repair, valid when hasCrossingFree (feasible)
	bool hasCrossingFree = false;
	uint64_t attemptedCrossingHash = 0;				// LinkBits hash of the candidate whose crossing repair was attempted (0 if none)
	DistanceList childDistances;					// To the members of the child's subpopulation, sorted by address
	DistanceList repairedDistances;					// To the feasible members, sorted by address
	DistanceList crossingFreeDistances;				// To the feasible members, sorted by address
	std::exception_ptr error;
	std::atomic < long long > finishedIndex{-1};	// Index of the last job finished in this slot

	explicit Job(const Individual & prototype) : child(prototype), repaired(prototype), crossingFree(prototype) {}
};

class WorkerPool
{
public:
	WorkerPool(const Params & params, const Population & population, std::vector < std::unique_ptr < Job > > & slots, int nbWorkers)
		: population(population), slots(slots), canonicalCorrelatedVertices(params.correlatedVertices), seed(params.ap.seed)
	{
		for (int w = 0; w < nbWorkers; w++)
		{
			workers.emplace_back(new Worker(params));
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

	// Makes job `index` available to the workers; its slot must be filled and jobs dispatched in order
	void dispatch(long long index)
	{
		nbDispatched.store(index + 1);
		workAvailable.notifyAll();
	}

	// Waits until job `index` has finished or giveUp() returns true; returns false in the latter case
	template < class Predicate >
	bool waitFinished(long long index, Predicate giveUp)
	{
		std::atomic < long long > & finishedIndex = slots[index % slots.size()]->finishedIndex;
		bool isFinished = false;
		jobFinished.wait([&] { return (isFinished = (finishedIndex.load() == index)) || giveUp(); });
		return isFinished;
	}

	// Stops the workers once they finish their current job, abandoning the jobs not yet started
	void stop()
	{
		isStopping.store(true);
		workAvailable.notifyAll();
		for (auto & worker : workers)
			if (worker->thread.joinable()) worker->thread.join();
	}

private:
	struct Worker
	{
		Params params;				// Own copy (sharing the problem data): random generator, penalties and correlated vertices are per job
		Split split;
		LocalSearch localSearch;
		std::thread thread;
		explicit Worker(const Params & params) : params(params), split(this->params), localSearch(this->params) {}
	};

	const Population & population;
	std::vector < std::unique_ptr < Job > > & slots;
	const std::vector < std::vector < int > > canonicalCorrelatedVertices;
	const int seed;
	std::vector < std::unique_ptr < Worker > > workers;
	std::atomic < long long > nbDispatched{0};
	std::atomic < long long > nextTicket{0};
	std::atomic < bool > isStopping{false};
	Event workAvailable;
	Event jobFinished;

	void workerLoop(Worker & worker)
	{
		while (true)
		{
			const long long index = nextTicket.fetch_add(1);
			workAvailable.wait([&] { return isStopping.load() || nbDispatched.load() > index; });
			if (isStopping.load()) return;
			Job & job = *slots[index % slots.size()];
			try
			{
				run(worker, job, index);
			}
			catch (...)
			{
				job.error = std::current_exception();
			}
			job.finishedIndex.store(index);
			jobFinished.notifyAll();
		}
	}

	void computeDistances(const Individual & indiv, const std::vector < const Individual * > & members, DistanceList & distances) const
	{
		distances.clear();
		for (const Individual * member : members)
			distances.emplace_back(member, population.brokenPairsDistance(indiv, *member));
		std::sort(distances.begin(), distances.end(), [](const DistanceList::value_type & a, const DistanceList::value_type & b)
			{ return std::less < const Individual * >()(a.first, b.first); });
	}

	void run(Worker & worker, Job & job, long long index)
	{
		// Every job starts from the same state whichever worker runs it and whatever it ran before
		Params & params = worker.params;
		params.penalties = job.penalties;
		params.ran.seed(streamSeed(seed, (uint64_t)index));
		for (int i = 1; i <= params.nbTerminals; i++)
		{
			params.correlatedVertices[i] = canonicalCorrelatedVertices[i];
			std::shuffle(params.correlatedVertices[i].begin(), params.correlatedVertices[i].end(), params.ran);
		}
		worker.localSearch.resetSearchOrder();

		if (job.kind == JobKind::Random)
		{
			job.child = Individual(params);
			worker.split.generalSplit(job.child, params.maxGroups, false);
		}
		else
			Genetic::crossoverOX(job.child, *job.parent1, *job.parent2, params, worker.split, false);

		worker.localSearch.run(job.child, job.penalties);
		computeDistances(job.child, job.child.eval.isSearchFeasible ? job.feasibleMembers : job.infeasibleMembers, job.childDistances);

		job.hasRepaired = false;
		if (!job.child.eval.isSearchFeasible && params.ran() % 2 == 0) // Repair half of the solutions in case of infeasibility
		{
			job.repaired = job.child;
			worker.localSearch.run(job.repaired, job.penalties.scaled(10.));
			if (job.repaired.eval.isSearchFeasible)
			{
				job.hasRepaired = true;
				computeDistances(job.repaired, job.feasibleMembers, job.repairedDistances);
			}
		}

		// Repair of the crossings, as in Population::repairCrossings (with the threshold and repair cache at dispatch)
		job.hasCrossingFree = false;
		job.attemptedCrossingHash = 0;
		const Individual & candidate = job.hasRepaired ? job.repaired : job.child;
		if (candidate.eval.isSearchFeasible && candidate.eval.nbCrossings > 0 && candidate.eval.length < job.outputThreshold
			&& !(job.repairedCrossingHashes &&
				std::binary_search(job.repairedCrossingHashes->begin(), job.repairedCrossingHashes->end(), candidate.linkBits.hash)))
		{
			job.attemptedCrossingHash = candidate.linkBits.hash;
			job.crossingFree = candidate;
			job.hasCrossingFree = worker.localSearch.repairCrossings(job.crossingFree);
			if (job.hasCrossingFree) computeDistances(job.crossingFree, job.feasibleMembers, job.crossingFreeDistances);
		}
	}
};

// Frees the individuals dropped by the population once no unfinished job can read them
class RetiredIndividuals
{
public:
	explicit RetiredIndividuals(Population & population) : population(population) { population.retiredIndividuals = &justRetired; }

	~RetiredIndividuals()
	{
		population.retiredIndividuals = NULL;
		for (Individual * indiv : justRetired) delete indiv;
		for (auto & entry : pending) delete entry.second;
	}

	// The individuals retired since the last call may be read by any job dispatched before nextDispatch,
	// and those retired earlier are freed once every job before their own bound has been committed
	void update(long long nextDispatch, long long nextCommit)
	{
		for (Individual * indiv : justRetired) pending.emplace_back(nextDispatch, indiv);
		justRetired.clear();
		while (!pending.empty() && pending.front().first <= nextCommit)
		{
			delete pending.front().second;
			pending.pop_front();
		}
	}

private:
	Population & population;
	std::vector < Individual * > justRetired;
	std::deque < std::pair < long long, Individual * > > pending;
};

} // namespace

void Genetic::runParallel()
{
	const int nbWorkers = params.ap.numThreads;
	const int window = std::max<int>(params.ap.window, nbWorkers);
	const int populationTarget = 4 * params.ap.mu;
	const Clock::time_point startTime = Clock::now();

	auto isPopulationEmpty = [&] { return population.getBestFeasible() == NULL && population.getBestInfeasible() == NULL; };
	auto isTimeUp = [&] { return params.ap.timeLimit != 0 && params.elapsedSeconds() >= params.ap.timeLimit; };

	// Individuals given before the run count towards the initial population, as in generatePopulation()
	const int nbGiven = (int)(population.getFeasibleSubpop().size() + population.getInfeasibleSubpop().size());
	if (params.verbose)
	{
		params.log() << "----- BUILDING INITIAL POPULATION AND RUNNING THE GENETIC ALGORITHM WITH " << nbWorkers << " THREADS AND A WINDOW OF " << window;
		if (nbGiven > 0) params.log() << ", STARTING FROM " << nbGiven << " GIVEN SOLUTIONS";
		params.log() << std::endl;
	}

	// Declared before the pool, so that the pool joins its threads before the individuals are freed
	RetiredIndividuals retired(population);

	Params prototypeParams(params); // Keeps params.ran untouched by the construction of the prototype
	const Individual prototype(prototypeParams);
	std::vector < std::unique_ptr < Job > > slots;
	for (int s = 0; s < window; s++) slots.emplace_back(new Job(prototype));
	WorkerPool pool(params, population, slots, nbWorkers);

	std::minstd_rand masterRan(streamSeed(params.ap.seed, UINT64_MAX));
	long long nextDispatch = 0;
	long long nextCommit = 0;
	int epoch = 0;
	int nbRandomPending = std::max<int>(0, populationTarget - nbGiven);	// Random jobs of this epoch not yet dispatched
	long long lastRandomJob = -1;			// Index of the last random job of this epoch, -1 if none
	bool isFitnessStale = true;
	int nbIter = 0;
	int nbIterNonProd = 1;
	long nbDiscarded = 0;
	int nbRestarts = 0;
	int nbRandomCommitted = 0;				// In the first epoch
	double initialPopulationSeconds = (nbRandomPending == 0) ? 0. : -1.;
	double waitingSeconds = 0.;

	while (true)
	{
		const bool isPopulationNonEmpty = !isPopulationEmpty();
		const bool timeUp = isTimeUp();
		if (isPopulationNonEmpty && timeUp) { termination = "time_limit"; break; }
		if (isPopulationNonEmpty && nbIterNonProd > params.ap.nbIter) break;

		// Dispatch every job the window allows. Offspring need a non-empty population, and once the
		// time is up the only job left to dispatch is the single random individual that the genetic
		// algorithm needs to start with
		while (nextDispatch < nextCommit + window)
		{
			const bool isRandom = (nbRandomPending > 0);
			if (!isRandom && isPopulationEmpty()) break;
			if (timeUp && (!isRandom || lastRandomJob >= nextCommit)) break;

			Job & job = *slots[nextDispatch % window];
			job.kind = isRandom ? JobKind::Random : JobKind::Offspring;
			job.epoch = epoch;
			job.penalties = params.penalties;
			job.outputThreshold = population.outputThreshold();
			job.repairedCrossingHashes = population.getRepairedCrossingHashes();
			job.feasibleMembers = population.getFeasibleSubpop();
			job.infeasibleMembers = population.getInfeasibleSubpop();
			if (isRandom)
			{
				nbRandomPending--;
				lastRandomJob = nextDispatch;
			}
			else
			{
				if (isFitnessStale) population.updateBiasedFitnesses();
				isFitnessStale = false;
				job.parent1 = &population.getBinaryTournament(masterRan);
				job.parent2 = &population.getBinaryTournament(masterRan);
			}
			pool.dispatch(nextDispatch++);
		}
		if (nextCommit == nextDispatch) throw std::logic_error("No job in progress: this should not occur in the parallel HGS");

		// Commit the oldest job, unless the time runs out while waiting for it
		const Clock::time_point waitStart = Clock::now();
		const bool isFinished = pool.waitFinished(nextCommit, [&] { return isPopulationNonEmpty && isTimeUp(); });
		waitingSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count();
		if (!isFinished) { termination = "time_limit"; break; }
		Job & job = *slots[nextCommit % window];
		if (job.error) std::rethrow_exception(job.error);

		if (job.epoch != epoch)
			nbDiscarded++; // Bred from the population before a restart
		else
		{
			// The penalties may have changed since the dispatch
			for (Individual * indiv : {&job.child, &job.repaired})
				indiv->eval.penalizedCost = indiv->eval.penalized(params.penalties);
			bool isNewBest = population.addIndividual(job.child, true, job.childDistances);
			if (job.hasRepaired) isNewBest = (population.addIndividual(job.repaired, false, job.repairedDistances) || isNewBest);
			if (job.attemptedCrossingHash != 0) population.recordCrossingRepair(job.attemptedCrossingHash);
			if (job.hasCrossingFree)
			{
				job.crossingFree.eval.penalizedCost = job.crossingFree.eval.penalized(params.penalties);
				isNewBest = (population.addIndividual(job.crossingFree, false, job.crossingFreeDistances) || isNewBest);
			}
			isFitnessStale = true;

			if (job.kind == JobKind::Random)
			{
				if (epoch == 0)
				{
					nbRandomCommitted++;
					if (nbRandomPending == 0 && nextCommit == lastRandomJob) initialPopulationSeconds = params.elapsedSeconds();
				}
			}
			else
			{
				/* TRACKING THE NUMBER OF ITERATIONS SINCE LAST SOLUTION IMPROVEMENT */
				if (isNewBest) nbIterNonProd = 1;
				else nbIterNonProd ++ ;

				/* DIVERSIFICATION, PENALTY MANAGEMENT AND TRACES */
				if (nbIter % params.ap.nbIterPenaltyManagement == 0) population.managePenalties();
				if (nbIter % params.ap.nbIterTraces == 0) population.printState(nbIter, nbIterNonProd);

				if (params.ap.timeLimit != 0 && nbIterNonProd == params.ap.nbIter)
				{
					population.reset();
					epoch++;
					nbRestarts++;
					nbRandomPending = populationTarget;
					lastRandomJob = -1;
					nbIterNonProd = 1;
				}
				nbIter++;
			}
		}
		nextCommit++;
		retired.update(nextDispatch, nextCommit);
	}
	pool.stop();

	if (params.verbose)
	{
		const double totalSeconds = std::chrono::duration<double>(Clock::now() - startTime).count();
		params.log() << "----- GENETIC ALGORITHM FINISHED AFTER " << nbIter << " ITERATIONS. TIME SPENT: " << params.elapsedSeconds() << std::endl;
		params.log() << "----- PARALLEL STATS | threads " << nbWorkers << " window " << window
			<< " | jobs dispatched " << nextDispatch << " committed " << nextCommit - nbDiscarded << " discarded " << nbDiscarded << " abandoned " << nextDispatch - nextCommit
			<< " | restarts " << nbRestarts
			<< " | initial population " << nbRandomCommitted << " in " << initialPopulationSeconds << " s"
			<< " | clones inserted " << population.nbClonesInserted
			<< " | master busy " << std::fixed << std::setprecision(3) << 1. - waitingSeconds / totalSeconds << std::defaultfloat << std::endl;
	}
}
