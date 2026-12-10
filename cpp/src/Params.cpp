#include "Params.h"
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>
#if defined(_WIN32)
#define NOMINMAX
#include <windows.h>
#else
#include <time.h>
#endif

std::shared_ptr < const ProblemData > prepareProblem(const Problem & problem)
{
	auto data = std::make_shared < ProblemData >();
	ProblemData & D = *data;
	const int R = problem.nbRoots;
	if (R < 1) throw std::invalid_argument("The problem must have at least one root.");
	if (problem.d2root.size() % size_t(R) != 0)
		throw std::invalid_argument("d2root length must be a multiple of nbRoots.");
	const int T = (int)(problem.d2root.size() / size_t(R));
	if (T > 46339)
		throw std::invalid_argument("Too many terminals for dense matrix indices.");
	if (T < 1) throw std::invalid_argument("The problem must have at least one terminal.");
	if ((int)problem.VertexC.size() != T + R)
		throw std::invalid_argument("VertexC must have one row per terminal plus one per root (" + std::to_string(T + R) + "), got " + std::to_string(problem.VertexC.size()) + ".");
	if (!problem.inflow.empty() && (int)problem.inflow.size() != T)
		throw std::invalid_argument("inflow must have one entry per terminal.");
	if (problem.linkLength.size() != problem.links.size())
		throw std::invalid_argument("linkLength must have one entry per link.");
	if (!problem.linkBlockage.empty() && problem.linkBlockage.size() != problem.links.size())
		throw std::invalid_argument("linkBlockage must be empty or have one entry per link.");

	D.topology = problem.topology;
	if (problem.capacity < 1) throw std::invalid_argument("capacity must be at least 1.");
	D.nbTerminals = T;
	D.nbRoots = R;
	const int N = T + 1;

	// Terminals, then roots, in the rows of VertexC: only used to price connections that are not available
	for (const auto & point : problem.VertexC)
		if (!std::isfinite(point[0]) || !std::isfinite(point[1])) throw std::invalid_argument("Coordinates must be finite.");
	D.inflow.assign(N, 0.);
	D.totalInflow = 0.;
	D.maxInflow = 0.;
	bool hasNonUnitInflow = false;
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		const int inflow = problem.inflow.empty() ? 1 : problem.inflow[t];
		if (inflow < 1) throw std::invalid_argument("The inflow of terminal " + std::to_string(t) + " must be at least 1.");
		if (inflow > problem.capacity) throw std::invalid_argument("capacity is below the inflow of some terminal.");
		if (inflow != 1) hasNonUnitInflow = true;
		D.inflow[i] = inflow;
		D.totalInflow += inflow;
		D.maxInflow = std::max<double>(D.maxInflow, inflow);
	}
	// Straight-line length between rows a and b of VertexC: the price of a connection that is not available
	auto straight = [&](size_t a, size_t b) { return std::hypot(problem.VertexC[a][0] - problem.VertexC[b][0], problem.VertexC[a][1] - problem.VertexC[b][1]); };

	// Feeders (terminal-major [i * R + r] for internal terminal i in 1..T and root r in 0..R-1)
	D.maxLength = 0.;
	D.feederLength.assign(size_t(N) * size_t(R), 0.);
	D.isFeederAvailable.assign(size_t(N) * size_t(R), 0);
	D.bestRoot.assign(N, 0);
	D.bestFeederLength.assign(N, 0.);
	D.hasAvailableFeeder.assign(N, 0);
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		int bestR = 0;
		bool bestAvail = false;
		double bestLen = std::numeric_limits<double>::infinity();
		for (int r = 0; r < R; r++)
		{
			const double length = problem.d2root[size_t(t) * size_t(R) + size_t(r)];
			if (std::isnan(length) || length < 0.)
				throw std::invalid_argument("The d2root of terminal " + std::to_string(t) + " must be non-negative or +inf.");
			const bool avail = std::isfinite(length);
			const double len = avail ? length : straight(size_t(t), size_t(T + r));
			D.isFeederAvailable[size_t(i) * size_t(R) + size_t(r)] = avail;
			D.feederLength[size_t(i) * size_t(R) + size_t(r)] = len;
			if (avail) D.maxLength = std::max<double>(D.maxLength, length);
			if (r == 0 || (avail != bestAvail ? avail : len < bestLen))
			{
				bestR = r;
				bestAvail = avail;
				bestLen = len;
			}
		}
		D.bestRoot[i] = bestR;
		D.bestFeederLength[i] = bestLen;
		D.hasAvailableFeeder[i] = bestAvail;
	}

	// Pairs of terminals: straight-line lengths, then the links.
	// pairLink encodes >= 0 for an available link, -1 for an unavailable terminal pair, -2 for root or self.
	D.pairLength.assign(N * N, 0.);
	D.pairLink.assign(N * N, -2);
	for (int i = 1; i < N; i++)
		for (int j = i + 1; j < N; j++)
		{
			const double d = straight(size_t(i - 1), size_t(j - 1));
			D.pairLength[i * N + j] = d;
			D.pairLength[j * N + i] = d;
			D.pairLink[i * N + j] = -1;
			D.pairLink[j * N + i] = -1;
		}
	const int E = (int)problem.links.size();
	D.nbLinks = E;
	D.nbLinkBits = E + T * R;
	D.linkU.resize(E);
	D.linkV.resize(E);
	D.linkBlockage.assign(E, 0.);
	for (int e = 0; e < E; e++)
	{
		const int u = problem.links[e][0], v = problem.links[e][1];
		if (u < 0 || u >= T || v < 0 || v >= T || u == v)
			throw std::invalid_argument("Link " + std::to_string(e) + " must join two distinct terminals in [0, " + std::to_string(T) + ").");
		const double length = problem.linkLength[e];
		if (!std::isfinite(length) || length < 0.) throw std::invalid_argument("The length of link " + std::to_string(e) + " must be finite and non-negative.");
		const int i = u + 1, j = v + 1;
		if (D.pairLink[i * N + j] >= 0) throw std::invalid_argument("Link " + std::to_string(e) + " repeats the link " + std::to_string(D.pairLink[i * N + j]) + ".");
		D.linkU[e] = i;
		D.linkV[e] = j;
		if (!problem.linkBlockage.empty())
		{
			D.linkBlockage[e] = problem.linkBlockage[e];
			if (!std::isfinite(D.linkBlockage[e]) || D.linkBlockage[e] < 0.)
				throw std::invalid_argument("Link blockage must be finite and non-negative.");
		}
		for (auto k : {i * N + j, j * N + i})
		{
			D.pairLength[k] = length;
			D.pairLink[k] = e;
		}
		D.maxLength = std::max<double>(D.maxLength, length);
	}

	// Crossings: pairwise mutually exclusive links
	std::vector < std::set < int > > conflictSets(E);
	for (const auto & pair : problem.conflictPairs)
	{
		const auto [e, f] = pair;
		if (e < 0 || e >= E || f < 0 || f >= E) throw std::invalid_argument("A crossing refers to an unknown link.");
		if (e != f) { conflictSets[e].insert(f); conflictSets[f].insert(e); }
	}
	D.conflictStart.assign(E + 1, 0);
	for (int e = 0; e < E; e++) D.conflictStart[e + 1] = D.conflictStart[e] + (int)conflictSets[e].size();
	D.conflicts.reserve(D.conflictStart[E]);
	for (int e = 0; e < E; e++) D.conflicts.insert(D.conflicts.end(), conflictSets[e].begin(), conflictSets[e].end());
	D.hasCrossings = !D.conflicts.empty();

	// Oriented half-CSR for evaluateCompleteCost: attach each conflict {e, f} once to the endpoint with
	// higher (conflict degree, link length, index), giving short low-degree links (e.g. Delaunay edges) out-degree 0
	D.evalConflictStart.assign(E + 1, 0);
	if (D.hasCrossings)
	{
		std::vector < std::vector < int > > oriented(E);
		for (int e = 0; e < E; e++)
		{
			const auto keyE = std::make_tuple((int)conflictSets[e].size(), problem.linkLength[e], e);
			for (int f : conflictSets[e])
			{
				const auto keyF = std::make_tuple((int)conflictSets[f].size(), problem.linkLength[f], f);
				if (keyE > keyF) oriented[e].push_back(f);
			}
		}
		for (int e = 0; e < E; e++) D.evalConflictStart[e + 1] = D.evalConflictStart[e] + (int)oriented[e].size();
		D.evalConflicts.reserve(D.evalConflictStart[E]);
		for (int e = 0; e < E; e++) D.evalConflicts.insert(D.evalConflicts.end(), oriented[e].begin(), oriented[e].end());

		// Dense upper-triangular bitset rows only when the conflict graph is genuinely dense
		const int wordsE = (E + 63) / 64;
		const double avgDeg = E > 0 ? double(D.conflicts.size()) / double(E) : 0.;
		if (avgDeg >= std::max(12., 0.5 * wordsE) && size_t(E) * size_t(wordsE) * sizeof(uint64_t) <= (4u << 20))
		{
			D.conflictMaskWords = wordsE;
			D.conflictMaskUpper.assign(size_t(E) * size_t(wordsE), 0ULL);
			D.conflictMaskLastWord.assign(E, -1);
			for (int e = 0; e < E; e++)
				for (int f : conflictSets[e])
					if (f > e)
					{
						const int w = f >> 6;
						D.conflictMaskUpper[size_t(e) * size_t(wordsE) + size_t(w)] |= (1ULL << (f & 63));
						if (w > D.conflictMaskLastWord[e]) D.conflictMaskLastWord[e] = w;
					}
		}
	}

	// Neighborhood restriction of the local search: the terminals linked to each terminal
	std::vector < std::set < int > > neighborSets(N);
	for (int e = 0; e < E; e++)
	{
		neighborSets[D.linkU[e]].insert(D.linkV[e]);
		neighborSets[D.linkV[e]].insert(D.linkU[e]);
	}
	D.neighbors.assign(N, {});
	for (int i = 1; i < N; i++) D.neighbors[i].assign(neighborSets[i].begin(), neighborSets[i].end());

	// Group bounds, from the feeder count bounds: a radial subtree has one feeder, a ring two
	const int feedersPerGroup = D.feedersPerGroup();
	const int groupCap = feedersPerGroup * problem.capacity;
	D.capacity = problem.capacity;
	D.armCapacity = (D.topology == Topology::Ringed && hasNonUnitInflow) ? problem.capacity : 0;
	if (problem.feedersMin < 0) throw std::invalid_argument("feedersMin must be non-negative.");
	if (problem.feedersMax < -1) throw std::invalid_argument("feedersMax must be non-negative or -1.");
	if (problem.feedersMax >= 0 && problem.feedersMax < problem.feedersMin) throw std::invalid_argument("feedersMax is below feedersMin.");
	// The feeders of rings are even in number, so an odd minimum rounds up and an odd maximum down
	D.groupsMin = (problem.feedersMin + feedersPerGroup - 1) / feedersPerGroup;
	D.maxGroups = problem.feedersMax == -1 ? T : std::min(problem.feedersMax / feedersPerGroup, T);
	if (problem.feedersMax >= 0 && D.groupsMin > problem.feedersMax / feedersPerGroup)
		throw std::invalid_argument("No even number of feeders lies within feedersMin and feedersMax for the rings.");
	if (D.groupsMin > T) throw std::invalid_argument("feedersMin exceeds the feeders of a group per terminal.");

	// Per-root feeder count and substation capacity bounds
	D.rootFeedersMin.assign(R, 0);
	D.rootFeedersMax.assign(R, INT_MAX);
	D.rootCapacity.assign(R, std::numeric_limits<double>::infinity());
	D.hasRootBounds = false;
	if (!problem.rootFeedersMin.empty())
	{
		if ((int)problem.rootFeedersMin.size() != R)
			throw std::invalid_argument("rootFeedersMin must be empty or have one entry per root.");
		for (int r = 0; r < R; r++)
		{
			if (problem.rootFeedersMin[r] < 0)
				throw std::invalid_argument("rootFeedersMin entries must be non-negative.");
			D.rootFeedersMin[r] = problem.rootFeedersMin[r];
			if (problem.rootFeedersMin[r] > 0) D.hasRootBounds = true;
		}
	}
	if (!problem.rootFeedersMax.empty())
	{
		if ((int)problem.rootFeedersMax.size() != R)
			throw std::invalid_argument("rootFeedersMax must be empty or have one entry per root.");
		for (int r = 0; r < R; r++)
		{
			if (problem.rootFeedersMax[r] < -1)
				throw std::invalid_argument("rootFeedersMax entries must be non-negative or -1.");
			if (problem.rootFeedersMax[r] >= 0)
			{
				D.rootFeedersMax[r] = problem.rootFeedersMax[r];
				if (D.rootFeedersMax[r] < D.rootFeedersMin[r])
					throw std::invalid_argument("rootFeedersMax is below rootFeedersMin for some root.");
				D.hasRootBounds = true;
			}
		}
	}
	bool hasRootCapacity = false;
	if (!problem.rootCapacity.empty())
	{
		if ((int)problem.rootCapacity.size() != R)
			throw std::invalid_argument("rootCapacity must be empty or have one entry per root.");
		for (int r = 0; r < R; r++)
		{
			if (problem.rootCapacity[r] < -1)
				throw std::invalid_argument("rootCapacity entries must be non-negative or -1.");
			if (problem.rootCapacity[r] > 0)
			{
				D.rootCapacity[r] = problem.rootCapacity[r];
				D.hasRootBounds = true;
				hasRootCapacity = true;
			}
		}
	}

	// A single root's bounds fold entirely into the global ones (below), so they need no tracking per root
	if (R == 1) D.hasRootBounds = hasRootCapacity = false;
	D.ringsBetweenRoots = D.topology == Topology::Ringed && !(hasRootCapacity && hasNonUnitInflow);

	// A ring kept at a single root gives it both its feeders, so each root's feeders are then even in number:
	// an odd minimum rounds up and an odd maximum down, as for the feeders over all roots
	if (D.topology == Topology::Ringed && (R == 1 || !D.ringsBetweenRoots))
		for (int r = 0; r < R; r++)
		{
			D.rootFeedersMin[r] += D.rootFeedersMin[r] % 2;
			if (D.rootFeedersMax[r] != INT_MAX) D.rootFeedersMax[r] -= D.rootFeedersMax[r] % 2;
			if (D.rootFeedersMin[r] > D.rootFeedersMax[r])
				throw std::invalid_argument("No even number of feeders lies within rootFeedersMin and rootFeedersMax of root "
					+ std::to_string(r) + ", whose rings cannot connect it to another root.");
		}

	// Every feeder is at one root, so the sums of the per-root bounds bound the feeders over all roots too
	long long sumMin = 0, sumMax = 0;
	bool allMaxFinite = true;
	double sumCap = 0.;
	bool allCapFinite = true;
	for (int r = 0; r < R; r++)
	{
		sumMin += D.rootFeedersMin[r];
		if (D.rootFeedersMax[r] == INT_MAX) allMaxFinite = false;
		else sumMax += D.rootFeedersMax[r];
		if (!std::isfinite(D.rootCapacity[r])) allCapFinite = false;
		else sumCap += D.rootCapacity[r];
	}
	D.groupsMin = std::max<long long>(D.groupsMin, (sumMin + feedersPerGroup - 1) / feedersPerGroup);
	if (allMaxFinite) D.maxGroups = std::min<long long>(D.maxGroups, sumMax / feedersPerGroup);
	if (D.groupsMin > D.maxGroups)
		throw std::invalid_argument("No number of feeders lies within feedersMin, feedersMax and the sums of rootFeedersMin and rootFeedersMax.");
	if (allCapFinite && sumCap < D.totalInflow)
		throw std::invalid_argument("rootCapacity cannot accommodate the total inflow.");

	if (problem.balanced)
	{
		if (hasNonUnitInflow) throw std::invalid_argument("balanced requires unit inflows.");
		const int minGroups = (T + groupCap - 1) / groupCap;
		const int g = std::max(minGroups, D.groupsMin);
		if (g > D.maxGroups) throw std::invalid_argument("The groups cannot accommodate the total inflow within the feeder bounds and capacity.");
		D.groupsMin = g;
		D.maxGroups = g;
		D.groupLoadMin = T / g;
		D.groupLoadMax = (T + g - 1) / g;
	}
	else
	{
		D.groupLoadMin = 0;
		D.groupLoadMax = groupCap;
	}
	if ((double)D.maxGroups * D.groupLoadMax < D.totalInflow) throw std::invalid_argument("The groups cannot accommodate the total inflow within the feeder bounds and capacity.");
	if (D.groupsMin > 0 && D.totalInflow < (double)D.groupsMin * D.groupLoadMin) throw std::invalid_argument("The total inflow cannot fill the groups of the minimum feeders to their minimum load.");

	// Safeguard against zero/subnormal or overflow length scales
	if (D.maxLength < 1.e-100 || D.maxLength > 1.e100)
		throw std::invalid_argument("The lengths are of very small or large scale. This could impact numerical stability. Please rescale the problem and run again.");
	D.lengthEps = 1.e-9 * D.maxLength;
	return data;
}

Params::Params(const Problem & problem, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: Params(prepareProblem(problem), ap, verbose, logStream) {}

Params::Params(std::shared_ptr<const ProblemData> prepared, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: verbose(verbose), ap(ap), logStream(&logStream), data(std::move(prepared))
{
	// This marks the starting time of the algorithm
	cpuStart = threadCpuSeconds();

	if (ap.numThreads < 1) throw std::invalid_argument("The number of threads must be at least 1.");
	if (ap.poolSize < 1) throw std::invalid_argument("The pool size must be at least 1.");
	if (ap.poolDepth < 1) throw std::invalid_argument("The pool depth must be at least 1.");

	if (!data) throw std::invalid_argument("Prepared problem must not be null.");
	if (ap.mu < 1 || ap.mu > INT_MAX / 4 || ap.lambda < 0 || ap.lambda > INT_MAX - ap.mu || ap.nbClose < 1 || ap.nbElite < 0 ||
		ap.nbIterNoImprovement < 1 || ap.maxIter < 0 || ap.maxRestarts < -1 || ap.nbIterPenaltyManagement < 1 || ap.nbIterTraces < 1 ||
		!std::isfinite(ap.minRelImprovement) || ap.minRelImprovement < 0. || ap.minRelImprovement >= 1. ||
		!std::isfinite(ap.timeLimit) || ap.timeLimit < 0.)
		throw std::invalid_argument("Invalid population, iteration or time limit.");
	if (ap.maxRestarts == -1 && ap.maxIter == 0 && ap.timeLimit == 0.)
		throw std::invalid_argument("At least one stopping criterion must be active: set timeLimit > 0, maxIter > 0, or maxRestarts >= 0.");
	if (!(ap.targetFeasible >= 0. && ap.targetFeasible <= 1.) ||
		!(ap.penaltyDecrease > 0. && ap.penaltyDecrease <= 1.) ||
		!std::isfinite(ap.penaltyIncrease) || ap.penaltyIncrease < 1.)
		throw std::invalid_argument("Invalid penalty adaptation parameters.");
	nbTerminals = data->nbTerminals;
	maxGroups = data->maxGroups;
	topology = data->topology;
	stride = nbTerminals + 1;
	correlatedVertices = data->neighbors;
	ran.seed(ap.seed);

	// A reasonable scale for the initial values of the penalties: the longest connection, per unit of
	// load for the load penalty. The adaptation keeps them within four orders of magnitude of these
	// values, whatever the scale of the lengths (HGS-CVRP's absolute bounds of 0.1 and 100000 suit
	// lengths in the thousands, and bind early on normalized ones). The genetic search does not penalize
	// crossings: see Population::repairCrossings
	const double length = data->maxLength;
	penalties.load = length / data->maxInflow;
	penalties.groups = length;
	penalties.link = length;
	penalties.crossing = 0.;
	penaltiesMin = penalties.scaled(1.e-4);
	penaltiesMax = penalties.scaled(1.e4);

	if (verbose)
		log() << "----- PROBLEM SUCCESSFULLY LOADED WITH " << nbTerminals << " TERMINALS, " << data->linkU.size() << " LINKS, "
			<< data->conflicts.size() / 2 << " CROSSING PAIRS AND UP TO " << maxGroups << " GROUPS" << std::endl;
}

double threadCpuSeconds()
{
#if defined(_WIN32)
	FILETIME creation, exit, kernel, user;
	if (!GetThreadTimes(GetCurrentThread(), &creation, &exit, &kernel, &user)) return 0.;
	const auto ticks = [](const FILETIME & t) { return (unsigned long long)t.dwHighDateTime << 32 | t.dwLowDateTime; };
	return 1.e-7 * (double)(ticks(kernel) + ticks(user)); // 100 ns units
#else
	timespec ts;
	clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
	return (double)ts.tv_sec + 1.e-9 * (double)ts.tv_nsec;
#endif
}

double Params::activeSeconds() const
{
	return parallelClock ? parallelClock() : (threadCpuSeconds() - cpuStart);
}
