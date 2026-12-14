#include "Params.h"
#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <time.h>
#endif
#include "Blockmap.h"
#include <climits>
#include <stdexcept>

std::shared_ptr < const ProblemData > prepareProblem(const Problem & problem)
{
	ProblemView view;
	view.topology = problem.topology;
	view.nbRoots = problem.nbRoots;
	view.vertexC = problem.VertexC.empty() ? nullptr : &problem.VertexC[0][0];
	view.nbVertices = problem.VertexC.size();
	view.d2root = problem.d2root.data();
	view.nbD2root = problem.d2root.size();
	view.links = problem.links.data();
	view.nbLinks = problem.links.size();
	view.linkLength = problem.linkLength.data();
	view.nbLinkLength = problem.linkLength.size();
	view.blockageTargets = problem.blockageTargets.data();
	view.nbBlockageTargets = problem.blockageTargets.size();
	view.blockageCoords = problem.blockageCoords.empty() ? nullptr : &problem.blockageCoords[0][0];
	view.nbBlockageCoords = problem.blockageCoords.size();
	view.crossingPairs = problem.crossingPairs.data();
	view.nbCrossingPairs = problem.crossingPairs.size();
	view.crossingTriples = problem.crossingTriples.data();
	view.nbCrossingTriples = problem.crossingTriples.size();
	view.inflow = problem.inflow.data();
	view.nbInflow = problem.inflow.size();
	view.capacity = problem.capacity;
	view.balanced = problem.balanced;
	view.feedersMin = problem.feedersMin;
	view.feedersMax = problem.feedersMax;
	view.rootFeedersMin = problem.rootFeedersMin.data();
	view.nbRootFeedersMin = problem.rootFeedersMin.size();
	view.rootFeedersMax = problem.rootFeedersMax.data();
	view.nbRootFeedersMax = problem.rootFeedersMax.size();
	view.rootCapacity = problem.rootCapacity.data();
	view.nbRootCapacity = problem.rootCapacity.size();
	return prepareProblem(view);
}

std::shared_ptr < const ProblemData > prepareProblem(const ProblemView & problem)
{
	auto data = std::make_shared < ProblemData >();
	ProblemData & D = *data;
	const int R = problem.nbRoots;
	if (R < 1) throw std::invalid_argument("The problem must have at least one root.");
	if (problem.nbD2root % size_t(R) != 0)
		throw std::invalid_argument("d2root length must be a multiple of nbRoots.");
	const int T = (int)(problem.nbD2root / size_t(R));
	if (T > 46339)
		throw std::invalid_argument("Too many terminals for dense matrix indices.");
	if (T < 1) throw std::invalid_argument("The problem must have at least one terminal.");
	if ((int)problem.nbVertices != T + R)
		throw std::invalid_argument("VertexC must have one row per terminal plus one per root (" + std::to_string(T + R) + "), got " + std::to_string(problem.nbVertices) + ".");
	if (problem.nbInflow != 0 && (int)problem.nbInflow != T)
		throw std::invalid_argument("inflow must have one entry per terminal.");
	if (problem.nbLinkLength != problem.nbLinks)
		throw std::invalid_argument("linkLength must have one entry per link.");

	D.topology = problem.topology;
	if (problem.capacity < 1) throw std::invalid_argument("capacity must be at least 1.");
	D.nbTerminals = T;
	D.nbRoots = R;
	const int N = T + 1;

	// Terminals, then roots, in the rows of VertexC: used to price unavailable connections and compute geometric blockage
	for (size_t v = 0; v < problem.nbVertices; v++)
		if (!std::isfinite(problem.vertexC[2 * v]) || !std::isfinite(problem.vertexC[2 * v + 1]))
			throw std::invalid_argument("Coordinates must be finite.");
	D.inflow.assign(N, 0.);
	D.totalInflow = 0.;
	D.maxInflow = 0.;
	bool hasNonUnitInflow = false;
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		const int inflow = problem.nbInflow == 0 ? 1 : problem.inflow[t];
		if (inflow < 1) throw std::invalid_argument("The inflow of terminal " + std::to_string(t) + " must be at least 1.");
		if (inflow > problem.capacity) throw std::invalid_argument("capacity is below the inflow of some terminal.");
		if (inflow != 1) hasNonUnitInflow = true;
		D.inflow[i] = inflow;
		D.totalInflow += inflow;
		D.maxInflow = std::max<double>(D.maxInflow, inflow);
	}
	// Straight-line length between rows a and b of VertexC: the price of a connection that is not available
	auto straight = [&](size_t a, size_t b) {
		return std::hypot(problem.vertexC[2 * a] - problem.vertexC[2 * b], problem.vertexC[2 * a + 1] - problem.vertexC[2 * b + 1]);
	};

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
	const int E = (int)problem.nbLinks;
	D.nbLinks = E;
	D.nbAvailableLinks = 0;
	D.nbLinkBits = E + T * R;
	D.linkU.resize(E);
	D.linkV.resize(E);
	std::vector < int > seenLink(size_t(N) * size_t(N), -1);
	for (int e = 0; e < E; e++)
	{
		const int u = problem.links[e][0], v = problem.links[e][1];
		if (u < 0 || u >= T || v < 0 || v >= T || u == v)
			throw std::invalid_argument("Link " + std::to_string(e) + " must join two distinct terminals in [0, " + std::to_string(T) + ").");
		const double length = problem.linkLength[e];
		if (std::isnan(length) || length < 0.)
			throw std::invalid_argument("The length of link " + std::to_string(e) + " must be non-negative or +inf.");
		const int i = u + 1, j = v + 1;
		if (seenLink[size_t(i) * N + j] >= 0)
			throw std::invalid_argument("Link " + std::to_string(e) + " repeats the link " + std::to_string(seenLink[size_t(i) * N + j]) + ".");
		seenLink[size_t(i) * N + j] = seenLink[size_t(j) * N + i] = e;
		D.linkU[e] = i;
		D.linkV[e] = j;
		if (std::isfinite(length))
		{
			for (auto k : {i * N + j, j * N + i})
			{
				D.pairLength[k] = length;
				D.pairLink[k] = e;
			}
			D.maxLength = std::max<double>(D.maxLength, length);
			D.nbAvailableLinks++;
		}
	}
	{
		BlockmapInput bmInput;
		bmInput.nbTerminals = T;
		bmInput.nbRoots = R;
		bmInput.vertexC = problem.vertexC;
		bmInput.nbVertices = problem.nbVertices;
		bmInput.links = problem.links;
		bmInput.nbLinks = problem.nbLinks;
		bmInput.linkLength = problem.linkLength;
		bmInput.blockageTargets = problem.blockageTargets;
		bmInput.nbBlockageTargets = problem.nbBlockageTargets;
		bmInput.blockageCoords = problem.blockageCoords;
		bmInput.nbBlockageCoords = problem.nbBlockageCoords;
		const int W = computeLinkBlockmapWords(bmInput, D.linkBlockmap, false);
		D.blockmapWords = E > 0 ? W : 0;
	}

	// Crossings: each link in at most one pair and two triples, and no two links crossing twice.
	// Validate over all links, then retain only crossings between available (finite-length) links
	// so unavailable (+inf) links never affect crossing tracking or local search.
	std::vector < int > seenMate(E, -1);
	std::vector < std::array < int, 2 > > seenTriplesOf(E, {-1, -1});
	D.crossMate.assign(E, -1);
	D.linkTriples.assign(E, {-1, -1});
	auto checkLink = [&](int e) {
		if (e < 0 || e >= E) throw std::invalid_argument("A crossing refers to an unknown link " + std::to_string(e) + ".");
	};
	auto linkPair = [](int e, int f) { return "Links " + std::to_string(e) + " and " + std::to_string(f); };
	auto alreadyCrosses = [&](int e, int f) {
		if (seenMate[e] == f) return true;
		const auto & te = seenTriplesOf[e];
		const auto & tf = seenTriplesOf[f];
		return (te[0] >= 0 && (te[0] == tf[0] || te[0] == tf[1])) || (te[1] >= 0 && (te[1] == tf[0] || te[1] == tf[1]));
	};
	bool hasCrossingPair = false;
	for (size_t p = 0; p < problem.nbCrossingPairs; p++)
	{
		const int e = problem.crossingPairs[p][0], f = problem.crossingPairs[p][1];
		checkLink(e);
		checkLink(f);
		if (e == f) throw std::invalid_argument("A crossing pair repeats link " + std::to_string(e) + ".");
		for (int g : {e, f})
			if (seenMate[g] >= 0) throw std::invalid_argument("Link " + std::to_string(g) + " is in more than one crossing pair.");
		seenMate[e] = f;
		seenMate[f] = e;
		if (std::isfinite(problem.linkLength[e]) && std::isfinite(problem.linkLength[f]))
		{
			D.crossMate[e] = f;
			D.crossMate[f] = e;
			hasCrossingPair = true;
		}
	}
	D.triples.reserve(problem.nbCrossingTriples);
	for (size_t inputQ = 0; inputQ < problem.nbCrossingTriples; inputQ++)
	{
		const auto & triple = problem.crossingTriples[inputQ];
		std::array < int, 3 > members = {-1, -1, -1};
		int n = 0;
		for (int e : triple)
		{
			if (e == -1) continue;
			checkLink(e);
			members[n++] = e;
		}
		if (n < 2) throw std::invalid_argument("A crossing triple must have at least two links.");
		for (int a = 0; a < n; a++)
			for (int b = a + 1; b < n; b++)
			{
				if (members[a] == members[b]) throw std::invalid_argument("A crossing triple repeats link " + std::to_string(members[a]) + ".");
				// Counted once per pair or triple they are in, two links crossing twice would count two crossings
				if (alreadyCrosses(members[a], members[b]))
					throw std::invalid_argument(linkPair(members[a], members[b]) + " cross in more than one crossing pair or triple.");
			}
		std::array < int, 3 > availMembers = {-1, -1, -1};
		int nAvail = 0;
		for (int k = 0; k < n; k++)
		{
			auto & seenSlots = seenTriplesOf[members[k]];
			if (seenSlots[1] >= 0) throw std::invalid_argument("Link " + std::to_string(members[k]) + " is in more than two crossing triples.");
			seenSlots[seenSlots[0] < 0 ? 0 : 1] = (int)inputQ;
			if (std::isfinite(problem.linkLength[members[k]]))
				availMembers[nAvail++] = members[k];
		}
		if (nAvail >= 2)
		{
			const int q = (int)D.triples.size();
			for (int k = 0; k < nAvail; k++)
			{
				auto & slots = D.linkTriples[availMembers[k]];
				slots[slots[0] < 0 ? 0 : 1] = q;
			}
			D.triples.push_back(availMembers);
		}
	}
	D.hasCrossings = hasCrossingPair || !D.triples.empty();

	// Neighborhood restriction of the local search: the terminals linked to each terminal by available links
	D.neighbors.assign(N, {});
	for (int e = 0; e < E; e++)
	{
		if (!std::isfinite(problem.linkLength[e])) continue;
		D.neighbors[D.linkU[e]].push_back(D.linkV[e]);
		D.neighbors[D.linkV[e]].push_back(D.linkU[e]);
	}
	for (int i = 1; i < N; i++)
		std::sort(D.neighbors[i].begin(), D.neighbors[i].end());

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
	if (problem.nbRootFeedersMin != 0)
	{
		if ((int)problem.nbRootFeedersMin != R)
			throw std::invalid_argument("rootFeedersMin must be empty or have one entry per root.");
		for (int r = 0; r < R; r++)
		{
			if (problem.rootFeedersMin[r] < 0)
				throw std::invalid_argument("rootFeedersMin entries must be non-negative.");
			D.rootFeedersMin[r] = problem.rootFeedersMin[r];
			if (problem.rootFeedersMin[r] > 0) D.hasRootBounds = true;
		}
	}
	if (problem.nbRootFeedersMax != 0)
	{
		if ((int)problem.nbRootFeedersMax != R)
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
	if (problem.nbRootCapacity != 0)
	{
		if ((int)problem.nbRootCapacity != R)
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
	if (ap.poolMaxDominators < 0) throw std::invalid_argument("The maximum number of pool dominators must be non-negative.");

	if (!data) throw std::invalid_argument("The prepared problem is missing.");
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
		log() << "----- PROBLEM SUCCESSFULLY LOADED WITH " << nbTerminals << " TERMINALS, " << data->nbAvailableLinks << " LINKS, "
			<< std::count_if(data->crossMate.begin(), data->crossMate.end(), [](int f) { return f >= 0; }) / 2 << " CROSSING PAIRS, "
			<< data->triples.size() << " CROSSING TRIPLES AND UP TO " << maxGroups << " GROUPS" << std::endl;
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
