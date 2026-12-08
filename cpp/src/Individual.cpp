#include "Individual.h"
#include <stdexcept>

namespace
{

// Optimal prefix size for a ring's balanced arm split and the resulting larger arm load
inline int optimalRingSplit(const ProblemData & data, const std::vector<int> & group, bool oneBased, double load, double & largerArm)
{
	double left = 0., imbalance = load;
	int split = 1;
	for (int k = 0; k < (int)group.size(); ++k)
	{
		const int idx = oneBased ? group[k] : (group[k] + 1);
		left += data.inflow[idx];
		const double difference = std::abs(2. * left - load);
		if (difference > imbalance) break;
		imbalance = difference;
		split = k + 1;
	}
	largerArm = (load + imbalance) / 2.;
	return split;
}

} // namespace

void Individual::evaluateCompleteCost(const Params & params, int knownCrossings)
{
	const ProblemData & data = params.d();
	eval = EvalIndiv();

	linkBits.reset(data.nbLinkBits);

	const bool needScan = data.hasCrossings && knownCrossings == EvalIndiv::UNKNOWN_CROSSINGS;
	const bool useDenseMask = data.conflictMaskWords > 0;
	int activeStack[512];
	std::vector<int> activeHeap;
	int * activePtr = activeStack;
	int nbActive = 0;
	if (needScan && params.nbTerminals > 512)
	{
		activeHeap.resize(params.nbTerminals);
		activePtr = activeHeap.data();
	}

	for (int r = 0; r < params.maxGroups; r++)
	{
		const std::vector < int > & group = chromR[r];
		if (group.empty()) continue;
		const int first = group.front(), last = group.back();
		double load = data.inflow[first];
		for (int k = 1; k < (int)group.size(); k++)
		{
			const int a = group[k - 1], b = group[k];
			eval.length += params.pairLength(a, b);
			const int e = params.pairLink(a, b);
			if (e >= 0)
			{
				eval.blockage += data.linkBlockage[e];
				linkBits.set(e);
				if (needScan && (useDenseMask ? (data.conflictMaskLastWord[e] >= 0) : (data.evalConflictStart[e] < data.evalConflictStart[e + 1])))
					activePtr[nbActive++] = e;
			}
			else
				eval.nbUnavailable++;
			load += data.inflow[b];
		}

		// Feeders: those of a ring's ends (twice the same one for a single terminal), or the one of a
		// radial subtree's ends chosen by groups()
		if (data.topology == Topology::Ringed)
		{
			for (int end : {first, last})
			{
				eval.length += data.feederLength[end];
				if (!data.isFeederAvailable[end]) eval.nbUnavailable++;
				linkBits.set(data.nbLinks + end - 1);
			}
		}
		else
		{
			const int end = isFedAtLast(data, first, last) ? last : first;
			eval.length += data.feederLength[end];
			if (!data.isFeederAvailable[end]) eval.nbUnavailable++;
			linkBits.set(data.nbLinks + end - 1);
		}

		if (data.armCapacity)
		{
			double larger = 0.;
			optimalRingSplit(data, group, true, load, larger);
			eval.loadViolation += std::max(0., larger - data.armCapacity);
		}
		eval.nbGroups++;
		eval.loadViolation += std::max<double>(0., load - data.groupLoadMax) + std::max<double>(0., data.groupLoadMin - load);
	}
	eval.groupsShortfall = std::max<int>(0, data.groupsMin - eval.nbGroups);
	eval.isSearchFeasible = (eval.loadViolation == 0. && eval.groupsShortfall == 0 && eval.nbUnavailable == 0);

	// Maintain LinkBits for search-feasible individuals, and successors/predecessors otherwise
	if (eval.isSearchFeasible)
	{
		linkBits.finalize();
		successors.clear();
		predecessors.clear();
	}
	else
	{
		linkBits.clear();
		successors.assign(params.nbTerminals + 1, 0);
		predecessors.assign(params.nbTerminals + 1, 0);
		for (int r = 0; r < params.maxGroups; r++)
		{
			const std::vector < int > & group = chromR[r];
			if (group.empty()) continue;
			predecessors[group.front()] = 0;
			for (int k = 1; k < (int)group.size(); k++)
			{
				predecessors[group[k]] = group[k - 1];
				successors[group[k - 1]] = group[k];
			}
			successors[group.back()] = 0;
		}
	}

	if (!data.hasCrossings)
		eval.nbCrossings = 0;
	else if (knownCrossings >= 0)
		eval.nbCrossings = knownCrossings;
	else if (!eval.isSearchFeasible)
		eval.nbCrossings = EvalIndiv::UNKNOWN_CROSSINGS;
	else
	{
		int count = 0;
		if (useDenseMask)
		{
			const int W = data.conflictMaskWords;
			const uint64_t * bits = linkBits.words.data();
			for (int idx = 0; idx < nbActive; ++idx)
			{
				const int e = activePtr[idx];
				const uint64_t * row = data.conflictMaskUpper.data() + size_t(e) * size_t(W);
				const int lastW = data.conflictMaskLastWord[e];
				for (int w = e >> 6; w <= lastW; ++w)
					count += LinkBits::popcnt64(bits[w] & row[w]);
			}
		}
		else
		{
			for (int idx = 0; idx < nbActive; ++idx)
			{
				const int e = activePtr[idx];
				for (int k = data.evalConflictStart[e]; k < data.evalConflictStart[e + 1]; ++k)
					count += linkBits.test(data.evalConflicts[k]);
			}
		}
		eval.nbCrossings = count;
	}

	eval.penalizedCost = eval.penalized(params.penalties);
	eval.isFeasible = eval.isSearchFeasible && eval.nbCrossings == 0;
}

int Individual::ensureCrossings(const Params & params)
{
	if (eval.nbCrossings != EvalIndiv::UNKNOWN_CROSSINGS) return eval.nbCrossings;
	const ProblemData & data = params.d();
	if (!data.hasCrossings)
	{
		eval.nbCrossings = 0;
		return 0;
	}
	// Deferred individuals always have successors populated
	int count = 0;
	for (int r = 0; r < params.maxGroups; r++)
	{
		const std::vector < int > & group = chromR[r];
		for (int k = 1; k < (int)group.size(); k++)
		{
			const int e = params.pairLink(group[k - 1], group[k]);
			if (e < 0) continue;
			for (int c = data.evalConflictStart[e]; c < data.evalConflictStart[e + 1]; ++c)
			{
				const int f = data.evalConflicts[c];
				const int u = data.linkU[f], v = data.linkV[f];
				if (successors[u] == v || successors[v] == u) count++;
			}
		}
	}
	eval.nbCrossings = count;
	eval.penalizedCost = eval.penalized(params.penalties);
	eval.isFeasible = eval.isSearchFeasible && eval.nbCrossings == 0;
	return count;
}

std::vector < std::vector < int > > Individual::groups(const Params & params) const
{
	std::vector < std::vector < int > > result;
	for (const std::vector < int > & group : chromR)
	{
		if (group.empty()) continue;
		result.emplace_back();
		const bool isReversed = params.topology == Topology::Radial && isFedAtLast(params.d(), group.front(), group.back());
		if (isReversed)
			for (auto it = group.rbegin(); it != group.rend(); ++it) result.back().push_back(*it - 1);
		else
			for (int i : group) result.back().push_back(i - 1);
	}
	return result;
}

std::vector < std::vector < int > > decodeGroupsFromLinkBits(const ProblemData & data, const LinkBits & bits)
{
	if (bits.nBits != data.nbLinkBits)
		throw std::invalid_argument("Input linkbits has " + std::to_string(bits.nBits)
			+ " bits, expected " + std::to_string(data.nbLinkBits) + ".");
	const int T = data.nbTerminals;
	const int E = data.nbLinks;
	std::vector<int> deg(T, 0);
	std::vector<std::array<int, 2>> adj(T, {-1, -1});
	bits.forEachBit(0, E, [&](int e) {
		const int u = data.linkU[e] - 1;
		const int v = data.linkV[e] - 1;
		if (deg[u] >= 2 || deg[v] >= 2)
			throw std::invalid_argument("Input linkbits has a terminal with degree above 2.");
		adj[u][deg[u]++] = v;
		adj[v][deg[v]++] = u;
	});

	std::vector<char> visited(T, 0);
	std::vector<std::vector<int>> groups;
	bits.forEachBit(E, E + T, [&](int bit) {
		const int start = bit - E;
		if (visited[start]) return;
		if (deg[start] == 2)
			throw std::invalid_argument("Input linkbits attaches a feeder to an interior terminal.");
		std::vector<int> group;
		int cur = start, prev = -1;
		while (cur >= 0)
		{
			if (visited[cur])
				throw std::invalid_argument("Input linkbits contains a cycle.");
			visited[cur] = 1;
			group.push_back(cur);
			int next = -1;
			for (int k = 0; k < deg[cur]; ++k)
				if (adj[cur][k] != prev) { next = adj[cur][k]; break; }
			prev = cur;
			cur = next;
		}
		if (group.size() > 1)
		{
			const bool backFed = bits.test(E + group.back());
			if (data.topology == Topology::Radial && backFed)
				throw std::invalid_argument("Input radial linkbits has feeders at both ends of a group.");
			if (data.topology == Topology::Ringed && !backFed)
				throw std::invalid_argument("Input ringed linkbits is missing a feeder at one end of a ring.");
		}
		groups.push_back(std::move(group));
	});

	for (int t = 0; t < T; ++t)
		if (!visited[t])
			throw std::invalid_argument("Input linkbits does not connect terminal " + std::to_string(t) + " to the root.");
	return groups;
}

std::vector < int > computeRingSplits(const ProblemData & data, const std::vector < std::vector < int > > & groups)
{
	std::vector<int> splits;
	if (!data.armCapacity) return splits;
	splits.reserve(groups.size());
	for (const auto & group : groups)
	{
		double load = 0.;
		for (int t : group) load += data.inflow[t + 1];
		double larger = 0.;
		splits.push_back(optimalRingSplit(data, group, false, load, larger));
	}
	return splits;
}

void Individual::allocateChromosomes(const Params & params)
{
	successors.clear();
	predecessors.clear();
	linkBits.clear();
	chromR = std::vector < std::vector <int> >(params.maxGroups);
	chromT.clear();
	chromT.reserve(params.nbTerminals);
	eval.penalizedCost = std::numeric_limits<double>::infinity();
}

void Individual::initFromGroups(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible)
{
	allocateChromosomes(params);

	// chromR has one entry per group slot, so a solution using more groups than that would write past its end
	if ((int)groups.size() > params.maxGroups)
		throw std::invalid_argument("Input solution has " + std::to_string(groups.size())
			+ " groups, more than the maximum of " + std::to_string(params.maxGroups));

	// The chromosomes, and the crossover operating on them, are only meaningful if every terminal is
	// visited exactly once, so a malformed solution is rejected rather than silently corrupting them
	const int T = params.nbTerminals;
	std::vector <bool> isVisited(T, false);
	for (int r = 0; r < (int)groups.size(); r++)
	{
		for (int terminal : groups[r])
		{
			if (terminal < 0 || terminal >= T)
				throw std::invalid_argument("Input solution visits " + std::to_string(terminal)
					+ ", which is not a terminal in [0, " + std::to_string(T) + ")");
			if (isVisited[terminal])
				throw std::invalid_argument("Input solution visits terminal " + std::to_string(terminal) + " more than once");
			isVisited[terminal] = true;
			chromT.push_back(terminal + 1);
			chromR[r].push_back(terminal + 1);
		}
	}
	if ((int)chromT.size() != T)
	{
		// Without duplicates or out-of-range entries, too few visits means a terminal was left out
		int missing = 0;
		while (missing < T && isVisited[missing]) missing++;
		throw std::invalid_argument("Input solution does not visit terminal " + std::to_string(missing));
	}

	evaluateCompleteCost(params);
	ensureCrossings(params);

	if (!allowInfeasible && !eval.isFeasible)
	{
		std::ostringstream reason;
		reason << "Input solution is infeasible:";
		if (eval.loadViolation > 0.) reason << " group loads outside the bounds by " << eval.loadViolation << ";";
		if (eval.groupsShortfall > 0)
			reason << " " << params.d().feedersPerGroup() * eval.groupsShortfall << " feeder(s) short of the minimum;";
		if (eval.nbUnavailable > 0) reason << " " << eval.nbUnavailable << " connection(s) not available;";
		if (eval.nbCrossings > 0) reason << " " << eval.nbCrossings << " crossing(s);";
		std::string message = reason.str();
		message.back() = '.';
		throw std::invalid_argument(message);
	}
}

Individual::Individual(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible)
{
	initFromGroups(params, groups, allowInfeasible);
}

Individual::Individual(Params & params, const uint8_t * packedLinkBits, size_t nBytes, bool allowInfeasible)
{
	const ProblemData & data = params.d();
	const LinkBits bits = LinkBits::unpackBigEndian(packedLinkBits, nBytes, data.nbLinkBits);
	initFromGroups(params, decodeGroupsFromLinkBits(data, bits), allowInfeasible);
}

Individual::Individual(Params & params)
{
	allocateChromosomes(params);
	for (int i = 1; i <= params.nbTerminals; i++) chromT.push_back(i);
	std::shuffle(chromT.begin(), chromT.end(), params.ran);
}
