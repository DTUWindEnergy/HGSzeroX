// SPDX-FileCopyrightText: 2020 Thibaut Vidal
// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT
// Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

#include "Params.h"
#include "Autotune.h"
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <ctime>
#endif
#include "Blockmap.h"
#include <climits>
#include <format>
#include <stdexcept>
#include <utility>

std::shared_ptr < const ProblemData > prepareProblem(const Problem & problem)
{
	return prepareProblem(ProblemView{
		.geometry = {
			.nRoots = problem.nRoots,
			.vertexC = problem.VertexC,
			.links = problem.links,
			.blockageTargets = problem.blockageTargets,
		},
		.topology = problem.topology,
		.d2root = problem.d2root,
		.linkLength = problem.linkLength,
		.unavailable = problem.unavailable,
		.crossingPairs = problem.crossingPairs,
		.crossingTriples = problem.crossingTriples,
		.inflow = problem.inflow,
		.capacity = problem.capacity,
		.balanced = problem.balanced,
		.feedersMin = problem.feedersMin,
		.feedersMax = problem.feedersMax,
		.rootFeedersMin = problem.rootFeedersMin,
		.rootFeedersMax = problem.rootFeedersMax,
		.rootCapacity = problem.rootCapacity,
	});
}

std::shared_ptr < const ProblemData > prepareProblem(const ProblemView & problem)
{
	auto data = std::make_shared < ProblemData >();
	ProblemData & D = *data;
	const int R = problem.geometry.nRoots;
	if (R < 1) throw std::invalid_argument("The problem must have at least one root.");
	if (problem.d2root.size() % size_t(R) != 0)
		throw std::invalid_argument("d2root length must be a multiple of nRoots.");
	const int T = (int)(problem.d2root.size() / size_t(R));
	if (T > 46339)
		throw std::invalid_argument("Too many terminals for dense matrix indices.");
	BlockmapInput geometry = problem.geometry;
	geometry.nTerminals = T;
	validateBlockmapGeometry(geometry);
	const auto vertexC = geometry.vertexC;
	const auto links = geometry.links;
	const auto linkLength = problem.linkLength;
	if (!problem.inflow.empty() && std::cmp_not_equal(problem.inflow.size(), T))
		throw std::invalid_argument("inflow must have one entry per terminal.");
	if (linkLength.size() != links.size())
		throw std::invalid_argument("linkLength must have one entry per inter-terminal link.");

	// Availability of the inter-terminal and feeder links, from their linkbits positions in unavailable
	const int E = (int)links.size();
	std::vector < char > linkAvailable(size_t(E), 1);
	std::vector < char > feederAvailable(size_t(T) * size_t(R), 1);
	for (int k : problem.unavailable)
	{
		if (k < 0 || k >= E + T * R)
			throw std::invalid_argument(std::format("unavailable entry {} is out of range [0, {}).", k, E + T * R));
		if (k < E) linkAvailable[size_t(k)] = 0;
		else feederAvailable[size_t(k - E)] = 0;
	}
	geometry.linkAvailable = linkAvailable;

	D.topology = problem.topology;
	if (problem.capacity < 1) throw std::invalid_argument("capacity must be at least 1.");
	D.nTerminals = T;
	D.nRoots = R;
	const int N = T + 1;

	// Terminals, then extra points, then roots, in the rows of VertexC: used to price the pairs of terminals that are
	// not inter-terminal links and to compute geometric blockage
	D.inflow.assign(N, 0.);
	D.totalInflow = 0.;
	D.maxInflow = 0.;
	bool hasNonUnitInflow = false;
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		const int inflow = problem.inflow.empty() ? 1 : problem.inflow[t];
		if (inflow < 1) throw std::invalid_argument(std::format("The inflow of terminal {} must be at least 1.", t));
		if (inflow > problem.capacity) throw std::invalid_argument("capacity is below the inflow of some terminal.");
		if (inflow != 1) hasNonUnitInflow = true;
		D.inflow[i] = inflow;
		D.totalInflow += inflow;
		D.maxInflow = std::max<double>(D.maxInflow, inflow);
	}

	// Feeder links (terminal-major [i * R + r] for internal terminal i in 1..T and root r in 0..R-1)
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
			const double len = problem.d2root[size_t(t) * size_t(R) + size_t(r)];
			if (!std::isfinite(len) || len < 0.)
				throw std::invalid_argument(std::format("The d2root of terminal {} must be finite and non-negative.", t));
			const bool avail = feederAvailable[size_t(t) * size_t(R) + size_t(r)];
			D.isFeederAvailable[size_t(i) * size_t(R) + size_t(r)] = avail;
			D.feederLength[size_t(i) * size_t(R) + size_t(r)] = len;
			if (avail) D.maxLength = std::max<double>(D.maxLength, len);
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

	// Pairs of terminals: straight-line lengths, then the inter-terminal links.
	// pairLink encodes >= 0 for an available inter-terminal link, -1 for an unavailable terminal pair, -2 for root or self.
	// The straight-line lengths, the price of a pair of terminals that is not an inter-terminal link, fill whole rows from the
	// coordinates laid out by axis, which the compiler vectorizes; the root's row and column and the diagonal
	// are then reset.
	std::vector < double > x(N, 0.), y(N, 0.);
	for (int i = 1; i < N; i++)
	{
		x[i] = vertexC[size_t(i - 1)][0];
		y[i] = vertexC[size_t(i - 1)][1];
	}
	D.pairLength.resize(size_t(N) * size_t(N));
	D.pairLink.assign(size_t(N) * size_t(N), -1);
	std::fill_n(D.pairLength.begin(), N, 0.);
	std::fill_n(D.pairLink.begin(), N, -2);
	for (int i = 1; i < N; i++)
	{
		double * row = D.pairLength.data() + size_t(i) * size_t(N);
		const double xi = x[i], yi = y[i];
		for (int j = 1; j < N; j++)
		{
			const double dx = x[j] - xi, dy = y[j] - yi;
			row[j] = std::sqrt(dx * dx + dy * dy);
		}
		row[0] = 0.;
		row[i] = 0.;
		D.pairLink[size_t(i) * size_t(N)] = -2;
		D.pairLink[size_t(i) * size_t(N) + size_t(i)] = -2;
	}
	D.nLinks = E;
	D.nAvailableLinks = 0;
	D.nLinkBits = E + T * R;
	D.linkU.resize(E);
	D.linkV.resize(E);
	for (int e = 0; e < E; e++)
	{
		const auto [u, v] = links[e];
		const double length = linkLength[e];
		if (!std::isfinite(length) || length < 0.)
			throw std::invalid_argument(std::format("The length of inter-terminal link {} must be finite and non-negative.", e));
		const int i = u + 1, j = v + 1;
		D.linkU[e] = i;
		D.linkV[e] = j;
		const bool avail = linkAvailable[size_t(e)];
		for (auto k : {i * N + j, j * N + i})
		{
			D.pairLength[k] = length;
			if (avail) D.pairLink[k] = e;
		}
		if (avail)
		{
			D.maxLength = std::max<double>(D.maxLength, length);
			D.nAvailableLinks++;
		}
	}
	const int W = computeLinkBlockmapWords(geometry, D.linkBlockmap, false);
	D.blockmapWords = E > 0 ? W : 0;

	// Crossings of inter-terminal links: each link in at most one pair and two triples, and no two links crossing twice.
	// Validate over all links, then retain only crossings between available links
	// so unavailable links never affect crossing tracking or local search.
	std::vector < int > seenMate(E, -1);
	std::vector < std::array < int, 2 > > seenTriplesOf(E, {-1, -1});
	D.crossMate.assign(E, -1);
	D.linkTriples.assign(E, {-1, -1});
	auto checkLink = [&](int e) {
		if (e < 0 || e >= E) throw std::invalid_argument(std::format("A crossing refers to an unknown link {}.", e));
	};
	auto linkPair = [](int e, int f) { return std::format("Links {} and {}", e, f); };
	auto alreadyCrosses = [&](int e, int f) { return ProblemData::crossesIn(seenMate, seenTriplesOf, e, f); };
	bool hasCrossingPair = false;
	for (const auto [e, f] : problem.crossingPairs)
	{
		checkLink(e);
		checkLink(f);
		if (e == f) throw std::invalid_argument(std::format("A crossing pair repeats link {}.", e));
		for (int g : {e, f})
			if (seenMate[g] >= 0) throw std::invalid_argument(std::format("Link {} is in more than one crossing pair.", g));
		seenMate[e] = f;
		seenMate[f] = e;
		if (linkAvailable[size_t(e)] && linkAvailable[size_t(f)])
		{
			D.crossMate[e] = f;
			D.crossMate[f] = e;
			hasCrossingPair = true;
		}
	}
	D.triples.reserve(problem.crossingTriples.size());
	for (size_t inputQ = 0; inputQ < problem.crossingTriples.size(); inputQ++)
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
				if (members[a] == members[b]) throw std::invalid_argument(std::format("A crossing triple repeats link {}.", members[a]));
				// Counted once per pair or triple they are in, two links crossing twice would count two crossings
				if (alreadyCrosses(members[a], members[b]))
					throw std::invalid_argument(linkPair(members[a], members[b]) + " cross in more than one crossing pair or triple.");
			}
		std::array < int, 3 > availMembers = {-1, -1, -1};
		int nAvail = 0;
		for (int k = 0; k < n; k++)
		{
			auto & seenSlots = seenTriplesOf[members[k]];
			if (seenSlots[1] >= 0) throw std::invalid_argument(std::format("Link {} is in more than two crossing triples.", members[k]));
			seenSlots[seenSlots[0] < 0 ? 0 : 1] = (int)inputQ;
			if (linkAvailable[size_t(members[k])])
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

	// Neighborhood restriction of the local search: the terminals linked to each terminal by available inter-terminal links
	D.neighbors.assign(N, {});
	for (int e = 0; e < E; e++)
	{
		if (!linkAvailable[size_t(e)]) continue;
		D.neighbors[D.linkU[e]].push_back(D.linkV[e]);
		D.neighbors[D.linkV[e]].push_back(D.linkU[e]);
	}
	for (int i = 1; i < N; i++)
		std::ranges::sort(D.neighbors[i]);

	// Group bounds, from the feeder link count bounds: a radial subtree has one feeder link, a ring two
	const int feedersPerGroup = D.feedersPerGroup();
	const int groupCap = feedersPerGroup * problem.capacity;
	D.capacity = problem.capacity;
	D.armCapacity = (D.topology == Topology::Ringed && hasNonUnitInflow) ? problem.capacity : 0;
	if (problem.feedersMin < 0) throw std::invalid_argument("feedersMin must be non-negative.");
	if (problem.feedersMax < -1) throw std::invalid_argument("feedersMax must be non-negative or -1.");
	if (problem.feedersMax >= 0 && problem.feedersMax < problem.feedersMin) throw std::invalid_argument("feedersMax is below feedersMin.");
	// The feeder links of rings are even in number, so an odd minimum rounds up and an odd maximum down
	D.groupsMin = (problem.feedersMin + feedersPerGroup - 1) / feedersPerGroup;
	D.maxGroups = problem.feedersMax == -1 ? T : std::min(problem.feedersMax / feedersPerGroup, T);
	if (problem.feedersMax >= 0 && D.groupsMin > problem.feedersMax / feedersPerGroup)
		throw std::invalid_argument("No even number of feeder links lies within feedersMin and feedersMax for the rings.");
	if (D.groupsMin > T) throw std::invalid_argument("feedersMin exceeds the feeder links of a group per terminal.");

	// Per-root feeder link count and substation capacity bounds
	D.rootFeedersMin.assign(R, 0);
	D.rootFeedersMax.assign(R, INT_MAX);
	D.rootCapacity.assign(R, std::numeric_limits<double>::infinity());
	D.hasRootBounds = false;
	auto checkRootBound = [&](std::span < const int > arr, const char * name, int minVal, const char * rangeMsg, auto && apply) {
		if (arr.empty()) return;
		if (std::cmp_not_equal(arr.size(), R)) throw std::invalid_argument(std::string(name) + " must be empty or have one entry per root.");
		for (int r = 0; r < R; r++)
		{
			if (arr[r] < minVal) throw std::invalid_argument(std::format("{} entries must be {}.", name, rangeMsg));
			apply(r, arr[r]);
		}
	};
	checkRootBound(problem.rootFeedersMin, "rootFeedersMin", 0, "non-negative", [&](int r, int v) {
		D.rootFeedersMin[r] = v;
		if (v > 0) D.hasRootBounds = true;
	});
	checkRootBound(problem.rootFeedersMax, "rootFeedersMax", -1, "non-negative or -1", [&](int r, int v) {
		if (v < 0) return;
		D.rootFeedersMax[r] = v;
		if (v < D.rootFeedersMin[r]) throw std::invalid_argument("rootFeedersMax is below rootFeedersMin for some root.");
		D.hasRootBounds = true;
	});
	bool hasRootCapacity = false;
	checkRootBound(problem.rootCapacity, "rootCapacity", -1, "non-negative or -1", [&](int r, int v) {
		if (v <= 0) return;
		D.rootCapacity[r] = v;
		D.hasRootBounds = true;
		hasRootCapacity = true;
	});

	// A single root's bounds fold entirely into the global ones (below), so they need no tracking per root
	if (R == 1) D.hasRootBounds = hasRootCapacity = false;
	D.ringsBetweenRoots = D.topology == Topology::Ringed && !(hasRootCapacity && hasNonUnitInflow);

	// A ring kept at a single root gives it both its feeder links, so each root's feeder links are then even in number:
	// an odd minimum rounds up and an odd maximum down, as for the feeder links over all roots
	if (D.topology == Topology::Ringed && (R == 1 || !D.ringsBetweenRoots))
		for (int r = 0; r < R; r++)
		{
			D.rootFeedersMin[r] += D.rootFeedersMin[r] % 2;
			if (D.rootFeedersMax[r] != INT_MAX) D.rootFeedersMax[r] -= D.rootFeedersMax[r] % 2;
			if (D.rootFeedersMin[r] > D.rootFeedersMax[r])
				throw std::invalid_argument(std::format("No even number of feeder links lies within rootFeedersMin and rootFeedersMax"
					" of root {}, whose rings cannot connect it to another root.", r));
		}

	// Every feeder link is at one root, so the sums of the per-root bounds bound the feeder links over all roots too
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
		throw std::invalid_argument("No number of feeder links lies within feedersMin, feedersMax and the sums of rootFeedersMin and rootFeedersMax.");
	if (allCapFinite && sumCap < D.totalInflow)
		throw std::invalid_argument("rootCapacity cannot accommodate the total inflow.");

	if (problem.balanced)
	{
		if (hasNonUnitInflow) throw std::invalid_argument("balanced requires unit inflows.");
		const int minGroups = (T + groupCap - 1) / groupCap;
		const int g = std::max(minGroups, D.groupsMin);
		if (g > D.maxGroups) throw std::invalid_argument("The groups cannot accommodate the total inflow within the feeder link bounds and capacity.");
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
	if ((double)D.maxGroups * D.groupLoadMax < D.totalInflow) throw std::invalid_argument("The groups cannot accommodate the total inflow within the feeder link bounds and capacity.");
	if (D.groupsMin > 0 && D.totalInflow < (double)D.groupsMin * D.groupLoadMin) throw std::invalid_argument("The total inflow cannot fill the groups of the minimum feeder links to their minimum load.");

	// Safeguard against zero/subnormal or overflow length scales
	if (D.maxLength < 1.e-100 || D.maxLength > 1.e100)
		throw std::invalid_argument("The lengths are of very small or large scale. This could impact numerical stability. Please rescale the problem and run again.");
	D.lengthEps = 1.e-9 * D.maxLength;
	return data;
}

Params::Params(const Problem & problem, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: Params(prepareProblem(problem), ap, verbose, logStream) {}

Params::Params(std::shared_ptr<const ProblemData> prepared, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: verbose(verbose), ap(ap), logStream(&logStream), data(std::move(prepared)), cpuStart(threadCpuSeconds())
{

	if (ap.nThreads < 1) throw std::invalid_argument("The number of threads must be at least 1.");
	if (ap.poolSize < 1) throw std::invalid_argument("The pool size must be at least 1.");
	if (ap.poolMaxDominators < 0) throw std::invalid_argument("The maximum number of pool dominators must be non-negative.");

	if (!data) throw std::invalid_argument("The prepared problem is missing.");
	if (ap.subpopSize < 1 || ap.subpopSize > INT_MAX / 2 || ap.gracePeriod < 0 || ap.gracePeriod >= ap.subpopSize || ap.nClose < 1 || ap.nElite < 0 ||
		ap.nIterNoImprovement < 1 || ap.maxIter < 0 || ap.maxRestarts < -1 || ap.nIterPenaltyManagement < 1 || ap.nIterTraces < 1 ||
		!std::isfinite(ap.minRelImprovement) || ap.minRelImprovement < 0. || ap.minRelImprovement >= 1. ||
		!std::isfinite(ap.timeLimit) || ap.timeLimit < 0.)
		throw std::invalid_argument("Invalid population, iteration or time limit.");
	if (ap.maxRestarts == -1 && ap.maxIter == 0 && ap.timeLimit == 0.)
		throw std::invalid_argument("At least one stopping criterion must be active: set timeLimit > 0, maxIter > 0, or maxRestarts >= 0.");
	if (!(ap.targetFeasible >= 0. && ap.targetFeasible <= 1.) ||
		!(ap.penaltyDecrease > 0. && ap.penaltyDecrease <= 1.) ||
		!std::isfinite(ap.penaltyIncrease) || ap.penaltyIncrease < 1.)
		throw std::invalid_argument("Invalid penalty adaptation parameters.");
	// Autotune sizes the population from the subpopulation size and grace period it was calibrated with
	if (ap.autotune)
	{
		this->ap.subpopSize = Autotune::kSubpopSize;
		this->ap.gracePeriod = Autotune::kGracePeriod;
	}
	nTerminals = data->nTerminals;
	maxGroups = data->maxGroups;
	topology = data->topology;
	stride = nTerminals + 1;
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
	penaltiesMin = penalties.scaled(1.e-4);
	penaltiesMax = penalties.scaled(1.e4);

	if (verbose)
		log() << "----- PROBLEM SUCCESSFULLY LOADED WITH " << nTerminals << " TERMINALS, " << data->nAvailableLinks << " INTER-TERMINAL LINKS, "
			<< std::ranges::count_if(data->crossMate, [](int f) { return f >= 0; }) / 2 << " CROSSING PAIRS, "
			<< data->triples.size() << " CROSSING TRIPLES AND UP TO " << maxGroups << " GROUPS" << std::endl;
}

double threadCpuSeconds()
{
#ifdef _WIN32
	FILETIME creation, exit, kernel, user;
	if (!GetThreadTimes(GetCurrentThread(), &creation, &exit, &kernel, &user)) return 0.;
	const auto ticks = [](const FILETIME & t) { return (unsigned long long)t.dwHighDateTime << 32 | t.dwLowDateTime; };
	return 1.e-7 * (double)(ticks(kernel) + ticks(user)); // 100 ns units
#else
	timespec ts{};
	clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
	return (double)ts.tv_sec + 1.e-9 * (double)ts.tv_nsec;
#endif
}
