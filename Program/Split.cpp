#include "Split.h"
#include <stdexcept>

template < class Visitor >
void Split::forEachGroup(int i, bool isLoadBounded, Visitor visit) const
{
	const ProblemData & data = params.d();
	const int T = params.nbTerminals;
	const double linkPenalty = params.penalties.link;
	const double loadAllowance = 1.5 * data.groupLoadMax;
	const int first = tour[i + 1];
	double linkCost = 0.;
	double load = 0.;
	double leftLoad = 0.;
	int split = i;
	for (int j = i + 1; j <= T; j++)
	{
		const int last = tour[j];
		if (j > i + 1) linkCost += params.pairCost(tour[j - 1], last, linkPenalty);
		load += data.inflow[last];
		if (isLoadBounded && j > i + 1 && load > loadAllowance) break;
		double armExcess = 0.;
		if (data.armCapacity)
		{
			while (split < j && std::abs(2. * (leftLoad + data.inflow[tour[split + 1]]) - load) <= std::abs(2. * leftLoad - load))
				leftLoad += data.inflow[tour[++split]];
			armExcess = std::max(0., std::max(leftLoad, load - leftLoad) - data.armCapacity);
		}
		const double loadPenalty = params.penalties.load * (armExcess + std::max<double>(0., load - data.groupLoadMax) + std::max<double>(0., data.groupLoadMin - load));
		visit(j, linkCost + groupFeederCost(data, first, last, j - i, linkPenalty) + loadPenalty);
	}
}

int Split::splitUnlimited(bool isLoadBounded)
{
	const int T = params.nbTerminals;
	std::vector < int > nbGroups(T + 1, 0);
	potential[0] = 0.;
	for (int j = 1; j <= T; j++) potential[j] = 1.e30;
	for (int i = 0; i < T; i++)
	{
		if (potential[i] > 1.e29) continue;
		forEachGroup(i, isLoadBounded, [&](int j, double cost) {
			if (potential[i] + cost < potential[j])
			{
				potential[j] = potential[i] + cost;
				pred[j] = i;
				nbGroups[j] = nbGroups[i] + 1;
			}
		});
	}
	return (potential[T] > 1.e29) ? -1 : nbGroups[T];
}

bool Split::splitLimited(int maxK, bool isLoadBounded)
{
	const int T = params.nbTerminals;
	const int N = T + 1;
	potential.resize(size_t(maxK + 1) * N);
	pred.resize(potential.size());
	for (int k = 0; k <= maxK; k++)
		for (int j = 0; j <= T; j++)
			potential[k * N + j] = 1.e30;
	potential[0] = 0.;
	for (int k = 0; k < maxK; k++)
		for (int i = k; i < T; i++)
		{
			const double base = potential[k * N + i];
			if (base > 1.e29) continue;
			forEachGroup(i, isLoadBounded, [&](int j, double cost) {
				double & target = potential[(k + 1) * N + j];
				if (base + cost < target)
				{
					target = base + cost;
					pred[(k + 1) * N + j] = i;
				}
			});
		}
	bool isReached = false;
	for (int k = 1; k <= maxK; k++)
		if (potential[k * N + T] < 1.e29)
		{
			isReached = true;
			potential[k * N + T] += params.penalties.groups * std::max<int>(0, params.d().groupsMin - k);
		}
	return isReached;
}

void Split::generalSplit(Individual & indiv, int nbMaxGroups, bool evaluate)
{
	const ProblemData & data = params.d();
	const int T = params.nbTerminals;
	const int N = T + 1;
	for (int p = 1; p <= T; p++) tour[p] = indiv.chromT[p - 1];
	for (auto & group : indiv.chromR) group.clear();

	auto fill = [&](int k, int end, auto predecessor) {
		for (int r = k - 1; r >= 0; r--)
		{
			const int begin = predecessor(r + 1, end);
			for (int p = begin + 1; p <= end; p++) indiv.chromR[r].push_back(tour[p]);
			end = begin;
		}
		if (end != 0) throw std::logic_error("Split did not reach the start of the tour: this should not occur in HGS");
	};

	// First without bounding the number of groups, which is cheap and usually within the bounds
	int nbGroups = splitUnlimited(true);
	if (nbGroups > 0 && nbGroups <= params.maxGroups && nbGroups >= data.groupsMin)
	{
		fill(nbGroups, T, [&](int, int end) { return pred[end]; });
		if (evaluate || data.armCapacity) indiv.evaluateCompleteCost(params);
		return;
	}

	// Otherwise with each number of groups up to the limit, choosing the cheapest with its penalty
	const int lowerBound = (int)std::ceil(data.totalInflow / data.groupLoadMax);
	const int maxK = std::min<int>(params.maxGroups, std::max<int>(std::max<int>(nbMaxGroups, lowerBound), data.groupsMin));
	if (!splitLimited(maxK, true) && !splitLimited(maxK, false))
		throw std::runtime_error("Split found no way of cutting the giant tour into groups: this should not occur in HGS");
	int bestK = -1;
	for (int k = 1; k <= maxK; k++)
		if (potential[k * N + T] < 1.e29 && (bestK < 0 || potential[k * N + T] < potential[bestK * N + T]))
			bestK = k;
	fill(bestK, T, [&](int k, int end) { return pred[k * N + end]; });
	if (evaluate || data.armCapacity) indiv.evaluateCompleteCost(params);
}

Split::Split(const Params & params): params(params)
{
	const int N = params.nbTerminals + 1;
	potential = std::vector < double >(N, 1.e30);
	pred = std::vector < int >(N, 0);
	tour = std::vector < int >(N, 0);
}
