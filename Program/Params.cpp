#include "Params.h"
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

std::shared_ptr < const ProblemData > prepareProblem(const Problem & problem, const AlgorithmParameters & ap)
{
	auto data = std::make_shared < ProblemData >();
	ProblemData & D = *data;
	const int T = (int)problem.d2root.size();
	if (problem.d2root.size() > 46339)
		throw std::invalid_argument("Too many terminals for dense matrix indices.");
	if (T < 1) throw std::invalid_argument("The problem must have at least one terminal.");
	if ((int)problem.VertexC.size() != T + 1)
		throw std::invalid_argument("VertexC must have one row per terminal plus one for the root (" + std::to_string(T + 1) + "), got " + std::to_string(problem.VertexC.size()) + ".");
	if (!problem.inflow.empty() && (int)problem.inflow.size() != T)
		throw std::invalid_argument("inflow must have one entry per terminal.");
	if (problem.linkLength.size() != problem.links.size())
		throw std::invalid_argument("linkLength must have one entry per link.");
	if (!problem.linkBlockage.empty() && problem.linkBlockage.size() != problem.links.size())
		throw std::invalid_argument("linkBlockage must be empty or have one entry per link.");

	if (ap.nbGranular < 1) throw std::invalid_argument("nbGranular must be positive.");
	D.nbGranular = ap.nbGranular;
	D.topology = problem.topology;
	D.armCapacity = problem.armCapacity;
	if (D.armCapacity < 0 || (D.armCapacity && D.topology != Topology::Ringed))
		throw std::invalid_argument("armCapacity must be positive for rings or zero when unused.");
	D.nbTerminals = T;
	const int N = T + 1;

	// Terminals and root (the root is the last row of VertexC, and internal index 0)
	for (const auto & point : problem.VertexC)
		if (!std::isfinite(point[0]) || !std::isfinite(point[1])) throw std::invalid_argument("Coordinates must be finite.");
	D.inflow.assign(N, 0.);
	D.coordX.assign(N, 0.);
	D.coordY.assign(N, 0.);
	D.polarAngle.assign(N, 0);
	D.coordX[0] = problem.VertexC[T][0];
	D.coordY[0] = problem.VertexC[T][1];
	D.totalInflow = 0.;
	D.maxInflow = 0.;
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		const int inflow = problem.inflow.empty() ? 1 : problem.inflow[t];
		if (D.armCapacity && inflow > D.armCapacity) throw std::invalid_argument("A terminal exceeds the ring arm capacity.");
		if (inflow < 1) throw std::invalid_argument("The inflow of terminal " + std::to_string(t) + " must be at least 1.");
		D.inflow[i] = inflow;
		D.totalInflow += inflow;
		D.maxInflow = std::max<double>(D.maxInflow, inflow);
		D.coordX[i] = problem.VertexC[t][0];
		D.coordY[i] = problem.VertexC[t][1];
		D.polarAngle[i] = CircleSector::positive_mod(32768. * atan2(D.coordY[i] - D.coordY[0], D.coordX[i] - D.coordX[0]) / PI);
	}
	auto straight = [&](int i, int j) { return std::hypot(D.coordX[i] - D.coordX[j], D.coordY[i] - D.coordY[j]); };

	// Feeders
	D.maxLength = 0.;
	D.feederLength.assign(N, 0.);
	D.isFeederAvailable.assign(N, 0);
	for (int t = 0; t < T; t++)
	{
		const int i = t + 1;
		const double length = problem.d2root[t];
		if (std::isnan(length) || length < 0.) throw std::invalid_argument("The d2root of terminal " + std::to_string(t) + " must be non-negative or +inf.");
		D.isFeederAvailable[i] = std::isfinite(length);
		D.feederLength[i] = std::isfinite(length) ? length : straight(0, i);
		if (D.isFeederAvailable[i]) D.maxLength = std::max<double>(D.maxLength, length);
	}

	// Pairs of terminals: straight-line lengths, then the links.
	// pairLink encodes >= 0 for an available link, -1 for an unavailable terminal pair, -2 for root or self.
	D.pairLength.assign(N * N, 0.);
	D.pairLink.assign(N * N, -2);
	for (int i = 1; i < N; i++)
		for (int j = i + 1; j < N; j++)
		{
			const double d = straight(i, j);
			D.pairLength[i * N + j] = d;
			D.pairLength[j * N + i] = d;
			D.pairLink[i * N + j] = -1;
			D.pairLink[j * N + i] = -1;
		}
	const int E = (int)problem.links.size();
	D.nbLinks = E;
	D.nbLinkBits = E + T;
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

	// Neighborhood restriction of the local search: the links of each terminal, shortest first. If i is
	// among the closest of j, then j is made a neighbor of i too, so that the relation is symmetric
	std::vector < std::set < int > > neighborSets(N);
	std::vector < std::vector < std::pair < double, int > > > linked(N);
	for (int e = 0; e < E; e++)
	{
		linked[D.linkU[e]].emplace_back(problem.linkLength[e], D.linkV[e]);
		linked[D.linkV[e]].emplace_back(problem.linkLength[e], D.linkU[e]);
	}
	for (int i = 1; i < N; i++)
	{
		std::sort(linked[i].begin(), linked[i].end());
		for (int k = 0; k < std::min<int>(ap.nbGranular, (int)linked[i].size()); k++)
		{
			neighborSets[i].insert(linked[i][k].second);
			neighborSets[linked[i][k].second].insert(i);
		}
	}
	D.neighbors.assign(N, {});
	for (int i = 1; i < N; i++) D.neighbors[i].assign(neighborSets[i].begin(), neighborSets[i].end());

	// Group bounds
	if (problem.groupLoadMax < 1) throw std::invalid_argument("groupLoadMax must be at least 1.");
	if (problem.groupLoadMax < D.maxInflow) throw std::invalid_argument("groupLoadMax is below the inflow of some terminal.");
	if (problem.groupLoadMin < 0 || problem.groupLoadMin > problem.groupLoadMax) throw std::invalid_argument("groupLoadMin must be in [0, groupLoadMax].");
	if (problem.groupsMin < 0) throw std::invalid_argument("groupsMin must be non-negative.");
	if (problem.groupsMax >= 0 && problem.groupsMax < problem.groupsMin) throw std::invalid_argument("groupsMax is below groupsMin.");
	D.groupLoadMax = problem.groupLoadMax;
	D.groupLoadMin = problem.groupLoadMin;
	D.groupsMin = problem.groupsMin;
	if (problem.groupsMax < -1) throw std::invalid_argument("groupsMax must be non-negative or -1.");
	D.maxGroups = problem.groupsMax == -1 ? T : std::min(problem.groupsMax, T);
	if (D.groupsMin > T) throw std::invalid_argument("groupsMin exceeds the number of terminals.");
	if ((double)D.maxGroups * D.groupLoadMax < D.totalInflow) throw std::invalid_argument("The groups cannot accommodate the total inflow within groupsMax and groupLoadMax.");
	if (D.groupsMin > 0 && D.totalInflow < (double)D.groupsMin * D.groupLoadMin) throw std::invalid_argument("The total inflow cannot fill groupsMin groups to groupLoadMin.");

	// Safeguard against numerical instability: the penalties are bounded in absolute terms
	if (D.maxLength < 0.1 || D.maxLength > 100000)
		throw std::invalid_argument("The lengths are of very small or large scale. This could impact numerical stability. Please rescale the problem and run again.");
	return data;
}

Params::Params(const Problem & problem, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: Params(prepareProblem(problem, ap), ap, verbose, logStream) {}

Params::Params(std::shared_ptr<const ProblemData> prepared, const AlgorithmParameters & ap, bool verbose, std::ostream & logStream)
	: verbose(verbose), ap(ap), logStream(&logStream), data(std::move(prepared))
{
	// This marks the starting time of the algorithm
	startTime = ThreadCpuTimer::now();
	startWallTime = std::chrono::steady_clock::now();

	if (ap.numThreads < 1) throw std::invalid_argument("The number of threads must be at least 1.");
	if (ap.window < 1) throw std::invalid_argument("The window must be at least 1.");
	if (ap.poolSize < 1) throw std::invalid_argument("The pool size must be at least 1.");
	if (ap.poolDepth < 1) throw std::invalid_argument("The pool depth must be at least 1.");

	if (!data || ap.nbGranular != data->nbGranular)
		throw std::invalid_argument("The neighborhood size must match the prepared problem.");
	if (ap.mu < 1 || ap.mu > INT_MAX / 4 || ap.lambda < 0 || ap.lambda > INT_MAX - ap.mu || ap.nbClose < 1 || ap.nbElite < 0 ||
		ap.nbIter < 0 || ap.nbIterPenaltyManagement < 1 || ap.nbIterTraces < 1 ||
		!std::isfinite(ap.timeLimit) || ap.timeLimit < 0.)
		throw std::invalid_argument("Invalid population, iteration or time limit.");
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

double Params::elapsedSeconds() const
{
	if (ap.numThreads > 1)
		return std::chrono::duration<double>(std::chrono::steady_clock::now() - startWallTime).count();
	return ThreadCpuTimer::elapsedSeconds(startTime);
}
