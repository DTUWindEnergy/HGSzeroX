#include "Individual.h"
#include <stdexcept>

void Individual::evaluateCompleteCost(const Params & params)
{
	const ProblemData & data = params.d();
	eval = EvalIndiv();
	ringSplits.clear();
	for (int r = 0; r < params.maxGroups; r++)
	{
		const std::vector < int > & group = chromR[r];
		if (group.empty()) continue;
		const int first = group.front(), last = group.back();
		double load = data.inflow[first];
		predecessors[first] = 0;
		for (int k = 1; k < (int)group.size(); k++)
		{
			eval.length += params.pairLength(group[k - 1], group[k]);
			if (params.isPairUnavailable(group[k - 1], group[k])) eval.nbUnavailable++;
			load += data.inflow[group[k]];
			predecessors[group[k]] = group[k - 1];
			successors[group[k - 1]] = group[k];
		}
		successors[last] = 0;

		// Feeders: those of a ring's ends (twice the same one for a single terminal), or the one of a
		// radial subtree's ends chosen by groups()
		if (data.topology == Topology::Ringed)
		{
			for (int end : {first, last})
			{
				eval.length += data.feederLength[end];
				if (!data.isFeederAvailable[end]) eval.nbUnavailable++;
			}
		}
		else
		{
			const int end = isFedAtLast(data, first, last) ? last : first;
			eval.length += data.feederLength[end];
			if (!data.isFeederAvailable[end]) eval.nbUnavailable++;
		}

		if (data.armCapacity)
		{
			double left = 0., imbalance = load;
			int split = 1;
			for (int k = 0; k < (int)group.size(); ++k)
			{
				left += data.inflow[group[k]];
				const double difference = std::abs(2. * left - load);
				if (difference > imbalance) break;
				imbalance = difference;
				split = k + 1;
			}
			ringSplits.push_back(split);
			const double larger = (load + imbalance) / 2.;
			eval.loadViolation += std::max(0., larger - data.armCapacity);
		}
		eval.nbGroups++;
		eval.loadViolation += std::max<double>(0., load - data.groupLoadMax) + std::max<double>(0., data.groupLoadMin - load);
	}
	eval.groupsShortfall = std::max<int>(0, data.groupsMin - eval.nbGroups);

	// Blockage and crossings of the links, once the successors are known (each crossing is seen twice)
	int crossingEnds = 0;
	for (int i = 1; i <= params.nbTerminals; i++)
	{
		const int j = successors[i];
		const int e = (j == 0) ? -1 : params.pairLink(i, j);
		if (e < 0) continue;
		eval.blockage += data.linkBlockage[e];
		for (int k = data.conflictStart[e]; k < data.conflictStart[e + 1]; k++)
		{
			const int f = data.conflicts[k];
			const int u = data.linkU[f], v = data.linkV[f];
			if (successors[u] == v || successors[v] == u) crossingEnds++;
		}
	}
	eval.nbCrossings = crossingEnds / 2;

	eval.penalizedCost = eval.penalized(params.penalties);
	eval.isSearchFeasible = (eval.loadViolation < MY_EPSILON && eval.groupsShortfall == 0 && eval.nbUnavailable == 0);
	eval.isFeasible = eval.isSearchFeasible && eval.nbCrossings == 0;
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

void Individual::allocateChromosomes(const Params & params)
{
	successors = std::vector <int>(params.nbTerminals + 1);
	predecessors = std::vector <int>(params.nbTerminals + 1);
	chromR = std::vector < std::vector <int> >(params.maxGroups);
	chromT.clear();
	chromT.reserve(params.nbTerminals);
	eval.penalizedCost = 1.e30;
}

Individual::Individual(Params & params, const std::vector < std::vector <int> > & groups, bool allowInfeasible)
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

	if (!allowInfeasible && !eval.isFeasible)
	{
		std::ostringstream reason;
		reason << "Input solution is infeasible:";
		if (eval.loadViolation >= MY_EPSILON) reason << " group loads outside the bounds by " << eval.loadViolation << ";";
		if (eval.groupsShortfall > 0) reason << " " << eval.groupsShortfall << " group(s) short of the minimum;";
		if (eval.nbUnavailable > 0) reason << " " << eval.nbUnavailable << " connection(s) not available;";
		if (eval.nbCrossings > 0) reason << " " << eval.nbCrossings << " crossing(s);";
		std::string message = reason.str();
		message.back() = '.';
		throw std::invalid_argument(message);
	}
}

Individual::Individual(Params & params)
{
	allocateChromosomes(params);
	for (int i = 1; i <= params.nbTerminals; i++) chromT.push_back(i);
	std::shuffle(chromT.begin(), chromT.end(), params.ran);
}
