#include "Individual.h"
#include <stdexcept>

namespace
{

// Optimal prefix size for a ring's balanced arm split and the resulting larger arm load. Of two equally balanced
// prefixes, the longer one if largerFirst (see largerArmFirst; the prefix of a single terminal may then be empty)
inline int optimalRingSplit(const ProblemData & data, const std::vector<int> & group, bool oneBased, bool largerFirst, double load, double & largerArm)
{
	double left = 0., imbalance = load;
	int split = largerFirst ? 1 : 0;
	for (int k = 0; k < (int)group.size(); ++k)
	{
		const int idx = oneBased ? group[k] : (group[k] + 1);
		left += data.inflow[idx];
		const double difference = std::abs(2. * left - load);
		if (largerFirst ? difference > imbalance : difference >= imbalance) break;
		imbalance = difference;
		split = k + 1;
	}
	largerArm = (load + imbalance) / 2.;
	return split;
}

} // namespace

void RootLoads::reset(int nbRoots)
{
	feeders.assign(size_t(nbRoots), 0);
	fixedLoad.assign(size_t(nbRoots), 0.);
	freeLoad.assign(size_t(nbRoots) * size_t(nbRoots), 0.);
}

void RootLoads::add(const ProblemData & data, RootPair roots, double load, int sign)
{
	if (roots.first == roots.last)
	{
		feeders[roots.first] += sign * (data.topology == Topology::Ringed ? 2 : 1);
		fixedLoad[roots.first] += sign * load;
		return;
	}
	const double free = std::max(0., std::min(load, 2. * data.capacity - load));
	for (int root : {roots.first, roots.last})
	{
		feeders[root] += sign;
		fixedLoad[root] += sign * (load - free) / 2.;
	}
	freeLoad[size_t(std::min(roots.first, roots.last)) * data.nbRoots + std::max(roots.first, roots.last)] += sign * free;
}

int RootLoads::feederViolation(const ProblemData & data) const
{
	int violation = 0;
	for (int r = 0; r < data.nbRoots; r++)
		violation += std::max(0, data.rootFeedersMin[r] - feeders[r]) + std::max(0, feeders[r] - data.rootFeedersMax[r]);
	return violation;
}

double RootLoads::overflow(const ProblemData & data) const
{
	const int R = data.nbRoots;
	double total = 0.;
	linkedRoots.clear();
	for (int a = 0; a < R; a++)
	{
		total += std::max(0., fixedLoad[a] - data.rootCapacity[a]);
		for (int b = a + 1; b < R; b++)
			if (freeLoad[size_t(a) * R + b] > 0.)
				for (int root : {a, b})
					if (std::find(linkedRoots.begin(), linkedRoots.end(), root) == linkedRoots.end()) linkedRoots.push_back(root);
	}
	// The free loads go to the spare capacities as a flow whose minimum cut is a set of roots (max-flow min-cut):
	// what cannot fit is the largest excess of the free load of the rings between roots of a set over the spare
	// capacity of the set. Only the roots of such rings matter, few in practice.
	const int k = (int)linkedRoots.size();
	double excess = 0.;
	for (unsigned set = 1; set < (1u << k); set++)
	{
		double setExcess = 0.;
		for (int i = 0; i < k; i++)
		{
			if (!(set >> i & 1)) continue;
			const int a = linkedRoots[i];
			setExcess -= std::max(0., data.rootCapacity[a] - fixedLoad[a]);
			for (int j = 0; j < k; j++)
				if (set >> j & 1 && linkedRoots[j] > a) setExcess += freeLoad[size_t(a) * R + linkedRoots[j]];
		}
		excess = std::max(excess, setExcess);
	}
	return total + excess;
}

void Individual::evaluateCompleteCost(const Params & params, int knownCrossings)
{
	const ProblemData & data = params.d();
	eval = EvalIndiv();

	linkBits.reset(data.nbLinkBits);

	const bool needScan = data.hasCrossings && knownCrossings == EvalIndiv::UNKNOWN_CROSSINGS;
	int activeStack[512];
	std::vector<int> activeHeap;
	int * activePtr = activeStack;
	int nbActive = 0;
	if (needScan && params.nbTerminals > 512)
	{
		activeHeap.resize(params.nbTerminals);
		activePtr = activeHeap.data();
	}

	const int R = data.nbRoots;
	RootLoads rootLoads;
	if (data.hasRootBounds) rootLoads.reset(R);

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
				linkBits.set(e);
				if (needScan && data.hasCrossing(e)) activePtr[nbActive++] = e;
			}
			else
				eval.nbUnavailable++;
			load += data.inflow[b];
		}

		// Feeders: those of a ring's ends (twice the same one for a single terminal at a single root), or the one
		// of a radial subtree's ends chosen by groups()
		const RootPair roots = data.hasRootBounds ? chromRoot[r] : defaultRoots(data, first, last);
		auto addFeeder = [&](int end, int root) {
			const size_t k = size_t(end) * size_t(R) + size_t(root);
			eval.length += data.feederLength[k];
			if (!data.isFeederAvailable[k]) eval.nbUnavailable++;
			linkBits.set(data.nbLinks + (end - 1) * R + root);
		};
		if (data.topology == Topology::Ringed)
		{
			addFeeder(first, roots.first);
			addFeeder(last, roots.last);
		}
		else
			addFeeder(isFedAtLastForRoot(data, first, last, roots.first) ? last : first, roots.first);
		if (data.hasRootBounds) rootLoads.add(data, roots, load, 1);

		if (data.armCapacity)
		{
			double larger = 0.;
			optimalRingSplit(data, group, true, true, load, larger);
			eval.loadViolation += std::max(0., larger - data.armCapacity);
		}
		eval.nbGroups++;
		eval.loadViolation += std::max<double>(0., load - data.groupLoadMax) + std::max<double>(0., data.groupLoadMin - load);
	}
	eval.groupsShortfall = std::max<int>(0, data.groupsMin - eval.nbGroups);
	if (data.hasRootBounds)
	{
		eval.rootFeedersViolation = rootLoads.feederViolation(data);
		eval.rootLoadViolation = rootLoads.overflow(data);
	}
	eval.isSearchFeasible = (eval.loadViolation == 0. && eval.groupsShortfall == 0
		&& eval.rootFeedersViolation == 0 && eval.rootLoadViolation == 0. && eval.nbUnavailable == 0);

	// Maintain LinkBits for search-feasible individuals and infeasible ones without unavailable links
	// (enabling fast XOR+POPCNT brokenPairsDistance in infeasibleSubpop). Keep successors/predecessors
	// for infeasible individuals as fallback for mixed comparisons and deferred ensureCrossings.
	if (eval.isSearchFeasible)
	{
		linkBits.finalize();
		successors.clear();
		predecessors.clear();
	}
	else
	{
		if (eval.nbUnavailable == 0) linkBits.finalize();
		else linkBits.clear();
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
		// Each crossing counted once, at its lower link: a triple with u links used counts their u(u-1)/2 crossings
		int count = 0;
		for (int idx = 0; idx < nbActive; ++idx)
		{
			const int e = activePtr[idx];
			data.forEachCrossing(e, [&](int f) { if (f > e && linkBits.test(f)) count++; });
		}
		eval.nbCrossings = count;
	}

	eval.penalizedCost = eval.penalized(params.penalties);
	eval.isFeasible = eval.isSearchFeasible && eval.nbCrossings == 0;
}

void Individual::computeBlockage(const Params & params, std::vector<int> & out, std::vector<uint64_t> & rootMask) const
{
	const ProblemData & data = params.d();
	const int R = data.nbRoots;
	out.assign(size_t(R), 0);
	const int W = data.blockmapWords;
	if (W == 0) return;

	rootMask.assign(size_t(R) * size_t(W), 0ULL);
	int activeStack[512];
	std::vector<int> activeHeap;
	int * activePtr = activeStack;
	int nbActive = 0;
	if (data.nbTerminals > 512)
	{
		activeHeap.resize(size_t(data.nbTerminals));
		activePtr = activeHeap.data();
	}

	for (int g = 0; g < params.maxGroups; g++)
	{
		const std::vector<int> & group = chromR[g];
		if (group.empty()) continue;
		const int first = group.front(), last = group.back();
		const RootPair roots = data.hasRootBounds ? chromRoot[g] : defaultRoots(data, first, last);

		// The terminals of each arm of a ring between two roots are connected to the root of that arm
		int split = (int)group.size();
		if (roots.first != roots.last)
		{
			double load = 0., larger = 0.;
			for (int t : group) load += data.inflow[t];
			split = optimalRingSplit(data, group, true, largerArmFirst(roots), load, larger);
		}
		for (int k = 0; k < (int)group.size(); k++)
		{
			const int t = group[k] - 1;
			uint64_t * mask = &rootMask[size_t(k < split ? roots.first : roots.last) * size_t(W)];
			mask[size_t(t >> 6)] |= (1ULL << (t & 63));
			if (k > 0)
			{
				const int e = params.pairLink(group[k - 1], group[k]);
				if (e >= 0) activePtr[nbActive++] = e;
			}
		}
	}

	const uint64_t * bmBase = data.linkBlockmap.data();
	const size_t linkStride = size_t(R) * size_t(W);
	for (int idx = 0; idx < nbActive; idx++)
	{
		const uint64_t * linkBm = bmBase + size_t(activePtr[idx]) * linkStride;
		for (int r = 0; r < R; r++)
		{
			const uint64_t * bm = linkBm + size_t(r) * size_t(W);
			const uint64_t * rm = &rootMask[size_t(r) * size_t(W)];
			int count = 0;
			for (int w = 0; w < W; w++)
				count += LinkBits::popcnt64(bm[w] & rm[w]);
			out[size_t(r)] += count;
		}
	}
}

std::vector<int> Individual::computeBlockage(const Params & params) const
{
	std::vector<int> out;
	std::vector<uint64_t> rootMask;
	computeBlockage(params, out, rootMask);
	return out;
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
			data.forEachCrossing(e, [&](int f) {
				const int u = data.linkU[f], v = data.linkV[f];
				if (f > e && (successors[u] == v || successors[v] == u)) count++;
			});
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
	for (int r = 0; r < (int)chromR.size(); r++)
	{
		const std::vector < int > & group = chromR[r];
		if (group.empty()) continue;
		result.emplace_back();
		const bool isReversed = params.topology == Topology::Radial && (params.d().hasRootBounds
			? isFedAtLastForRoot(params.d(), group.front(), group.back(), chromRoot[r].first)
			: isFedAtLast(params.d(), group.front(), group.back()));
		if (isReversed)
			for (auto it = group.rbegin(); it != group.rend(); ++it) result.back().push_back(*it - 1);
		else
			for (int i : group) result.back().push_back(i - 1);
	}
	return result;
}

std::vector < RootPair > Individual::groupRoots(const Params & params) const
{
	const ProblemData & data = params.d();
	std::vector < RootPair > roots;
	for (int r = 0; r < (int)chromR.size(); r++)
		if (!chromR[r].empty())
			roots.push_back(data.hasRootBounds ? chromRoot[r] : defaultRoots(data, chromR[r].front(), chromR[r].back()));
	return roots;
}

std::vector < std::vector < int > > decodeGroupsFromLinkBits(const ProblemData & data, const LinkBits & bits, std::vector < RootPair > * outGroupRoots)
{
	if (bits.nBits != data.nbLinkBits)
		throw std::invalid_argument("Input linkbits has " + std::to_string(bits.nBits)
			+ " bits, expected " + std::to_string(data.nbLinkBits) + ".");
	const int T = data.nbTerminals;
	const int E = data.nbLinks;
	const int R = data.nbRoots;
	const bool isRinged = data.topology == Topology::Ringed;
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

	// The roots of the feeders of each terminal: one at most for a radial subtree; for a ring, two only for a
	// ring of a single terminal between two roots (one feeder bit stands for both feeders to the same root)
	std::vector<int> nbFeeders(T, 0);
	std::vector<std::array<int, 2>> feederRoot(T, {-1, -1});
	bits.forEachBit(E, E + T * R, [&](int bit) {
		const int rel = bit - E;
		const int t = rel / R;
		const int r = rel % R;
		if (nbFeeders[t] >= (isRinged ? 2 : 1))
			throw std::invalid_argument("Input linkbits attaches terminal " + std::to_string(t) + " to too many roots.");
		feederRoot[t][nbFeeders[t]++] = r;
	});

	std::vector<char> visited(T, 0);
	std::vector<std::vector<int>> groups;
	if (outGroupRoots) outGroupRoots->clear();
	for (int start = 0; start < T; ++start)
	{
		if (nbFeeders[start] == 0 || visited[start]) continue;
		if (deg[start] == 2)
			throw std::invalid_argument("Input linkbits attaches a feeder to an interior terminal.");
		if (nbFeeders[start] == 2 && deg[start] > 0)
			throw std::invalid_argument("Input linkbits attaches an end of a ring to two roots.");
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
		RootPair roots{feederRoot[start][0], feederRoot[start][nbFeeders[start] - 1]};
		if (group.size() > 1)
		{
			const int back = group.back();
			if (!isRinged && nbFeeders[back] > 0)
				throw std::invalid_argument("Input radial linkbits has feeders at both ends of a group.");
			if (isRinged && nbFeeders[back] == 0)
				throw std::invalid_argument("Input ringed linkbits is missing a feeder at one end of a ring.");
			if (nbFeeders[back] == 2)
				throw std::invalid_argument("Input linkbits attaches an end of a ring to two roots.");
			if (isRinged) roots.last = feederRoot[back][0];
		}
		groups.push_back(std::move(group));
		if (outGroupRoots) outGroupRoots->push_back(roots);
	}

	for (int t = 0; t < T; ++t)
		if (!visited[t])
			throw std::invalid_argument("Input linkbits does not connect terminal " + std::to_string(t) + " to a root.");
	return groups;
}

namespace
{

// Moves the open points of the rings between two roots, from their balanced splits, until no root takes more than
// its capacity, or as close as can be: one terminal at a time, from a root above its capacity to one below it,
// along a chain of rings between two roots that can each move a terminal from one arm to the other (unit inflows,
// whose arms hold at most data.capacity terminals). Each step is an augmenting path of the flow of RootLoads::overflow.
void openWithinRootCapacities(const ProblemData & data, const std::vector < std::vector < int > > & groups,
	const std::vector < RootPair > & roots, std::vector < int > & splits)
{
	const int R = data.nbRoots;
	std::vector < double > load(R, 0.);
	for (size_t g = 0; g < groups.size(); g++)
	{
		load[roots[g].first] += splits[g];
		load[roots[g].last] += (int)groups[g].size() - splits[g];
	}
	// The root at the other end of ring g, if it can move a terminal from the arm of root from to that end
	auto shiftsTo = [&](size_t g, int from) {
		const RootPair rp = roots[g];
		const int n = (int)groups[g].size();
		if (rp.first == rp.last) return -1;
		if (from == rp.first) return splits[g] > std::max(0, n - data.capacity) ? rp.last : -1;
		if (from == rp.last) return splits[g] < std::min(n, data.capacity) ? rp.first : -1;
		return -1;
	};
	for (int over = 0; over < R; over++)
		while (load[over] > data.rootCapacity[over])
		{
			// Breadth-first search over the roots, from the one above its capacity, for one with a terminal to spare
			std::vector < int > via(R, -1), queue{over};
			int target = -1;
			for (size_t q = 0; q < queue.size() && target < 0; q++)
				for (size_t g = 0; g < groups.size() && target < 0; g++)
				{
					const int to = shiftsTo(g, queue[q]);
					if (to < 0 || to == over || via[to] >= 0) continue;
					via[to] = (int)g;
					queue.push_back(to);
					if (load[to] + 1. <= data.rootCapacity[to]) target = to;
				}
			if (target < 0) break;
			for (int r = target; r != over; )
			{
				const int g = via[r];
				const int from = roots[g].first == r ? roots[g].last : roots[g].first;
				splits[g] += from == roots[g].first ? -1 : 1;
				r = from;
			}
			load[over]--;
			load[target]++;
		}
}

} // namespace

std::vector < int > computeRingSplits(const ProblemData & data, const std::vector < std::vector < int > > & groups,
	const std::vector < RootPair > * roots)
{
	std::vector<int> splits;
	const bool opensForRoots = roots && data.hasRootBounds && data.ringsBetweenRoots && !data.armCapacity
		&& std::any_of(data.rootCapacity.begin(), data.rootCapacity.end(), [](double c) { return std::isfinite(c); });
	if (data.topology != Topology::Ringed) return splits;
	splits.reserve(groups.size());
	const size_t N = size_t(data.nbTerminals) + 1;
	for (size_t g = 0; g < groups.size(); g++)
	{
		const auto & group = groups[g];
		const RootPair rp = (roots && g < roots->size()) ? (*roots)[g] : RootPair();
		double load = 0.;
		for (int t : group) load += data.inflow[t + 1];
		double larger = 0.;
		int split = optimalRingSplit(data, group, false, largerArmFirst(rp), load, larger);
		// Of two equally balanced splits, which differ by a middle terminal (the last of the first arm), a ring at a
		// single root opens at the longer of that terminal's links, as OptiWindNet does (loads._ring_split_position)
		if (rp.first == rp.last && split > 1)
		{
			double left = 0.;
			for (int k = 0; k < split - 1; k++) left += data.inflow[group[k] + 1];
			const int before = group[split - 2] + 1, middle = group[split - 1] + 1, after = group[split] + 1;
			if (std::abs(2. * left - load) == std::abs(2. * (left + data.inflow[middle]) - load)
				&& data.pairLength[before * N + middle] > data.pairLength[middle * N + after])
				split--;
		}
		splits.push_back(split);
	}
	if (opensForRoots) openWithinRootCapacities(data, groups, *roots, splits);
	return splits;
}

void Individual::allocateChromosomes(const Params & params)
{
	successors.clear();
	predecessors.clear();
	linkBits.clear();
	chromR = std::vector < std::vector <int> >(params.maxGroups);
	chromRoot.assign(params.maxGroups, RootPair());
	eval.penalizedCost = std::numeric_limits<double>::infinity();
}

void Individual::initFromGroups(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible, const std::vector < RootPair > * groupRoots)
{
	allocateChromosomes(params);
	const ProblemData & data = params.d();

	// chromR has one entry per group slot, so a solution using more groups than that would write past its end
	if ((int)groups.size() > params.maxGroups)
		throw std::invalid_argument("Input solution has " + std::to_string(groups.size())
			+ " groups, more than the maximum of " + std::to_string(params.maxGroups));

	// The chromosomes, and the crossover operating on them, are only meaningful if every terminal is
	// visited exactly once, so a malformed solution is rejected rather than silently corrupting them
	const int T = params.nbTerminals;
	std::vector <bool> isVisited(T, false);
	int nbVisited = 0;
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
			nbVisited++;
			chromR[r].push_back(terminal + 1);
		}
		if (!chromR[r].empty() && data.hasRootBounds)
		{
			if (!groupRoots || r >= (int)groupRoots->size())
				chromRoot[r] = defaultRoots(data, chromR[r].front(), chromR[r].back());
			else if ((*groupRoots)[r].first != (*groupRoots)[r].last && !data.ringsBetweenRoots)
				throw std::invalid_argument("Input solution connects a ring to two roots, which root capacities with unequal inflows do not allow.");
			else
				chromRoot[r] = (*groupRoots)[r];
		}
	}
	if (nbVisited != T)
	{
		// Without duplicates or out-of-range entries, too few visits means a terminal was left out
		int missing = 0;
		while (missing < T && isVisited[missing]) missing++;
		throw std::invalid_argument("Input solution does not visit terminal " + std::to_string(missing));
	}

	evaluateCompleteCost(params);
	ensureCrossings(params);

	// Unavailable (+inf) links or feeders are allowed in initial solutions so they can seed the
	// infeasible subpopulation and be repaired; load, feeder, root, and crossing violations still fail.
	const bool hasHardViolation = eval.loadViolation > 0. || eval.groupsShortfall > 0
		|| eval.rootFeedersViolation > 0 || eval.rootLoadViolation > 0. || eval.nbCrossings > 0;
	if (!allowInfeasible && hasHardViolation)
	{
		std::ostringstream reason;
		reason << "Input solution is infeasible:";
		if (eval.loadViolation > 0.) reason << " group loads outside the bounds by " << eval.loadViolation << ";";
		if (eval.groupsShortfall > 0)
			reason << " " << data.feedersPerGroup() * eval.groupsShortfall << " feeder(s) short of the minimum;";
		if (eval.rootFeedersViolation > 0) reason << " " << eval.rootFeedersViolation << " per-root feeder bound violation(s);";
		if (eval.rootLoadViolation > 0.) reason << " per-root capacity exceeded by " << eval.rootLoadViolation << ";";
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
	std::vector<RootPair> roots;
	auto decoded = decodeGroupsFromLinkBits(data, bits, &roots);
	initFromGroups(params, decoded, allowInfeasible, &roots);
}

Individual::Individual(const Params & params)
{
	allocateChromosomes(params);
}
