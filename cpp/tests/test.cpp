// SPDX-FileCopyrightText: 2026 Technical University of Denmark
// SPDX-License-Identifier: MIT

//
// Functional tests of the C++ interface (Problem, Params, Genetic, Population) on grid problems: the
// terminals of a grid are linked to their horizontal, vertical and diagonal neighbors, and the two
// diagonals of each cell cross. Built with HGS_CHECK_MOVES, the local search also verifies the pricing
// of every move it applies.
//

#include "Blockmap.h"
#include "Genetic.h"
#include "Solve.h"
#include "instances.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Unlike assert, also active in release builds
#define CHECK(condition) do { if (!(condition)) throw std::runtime_error(std::string("CHECK failed at line ") + std::to_string(__LINE__) + ": " #condition); } while (0)

static int nFailures = 0;

template < class Test >
static void run(const std::string & name, Test test)
{
	try
	{
		test();
		std::cout << "[ OK ] " << name << std::endl;
	}
	catch (const std::exception & e)
	{
		nFailures++;
		std::cout << "[FAIL] " << name << ": " << e.what() << std::endl;
	}
}

// Grid of rows x cols terminals at unit spacing, the root at (rootX, rootY). Each link is dropped with
// probability dropRate (the diagonals only, so that the grid stays connected).
static Problem grid(int rows, int cols, double rootX, double rootY, Topology topology, int capacity, double dropRate = 0., unsigned seed = 1)
{
	std::mt19937 rng(seed);
	std::uniform_real_distribution < double > uniform(0., 1.);
	Problem problem;
	problem.topology = topology;
	auto id = [&](int r, int c) { return r * cols + c; };
	for (int r = 0; r < rows; r++)
		for (int c = 0; c < cols; c++)
		{
			problem.VertexC.push_back({(double)c, (double)r});
			problem.d2root.push_back(std::hypot(c - rootX, r - rootY));
		}
	problem.VertexC.push_back({rootX, rootY});
	auto addLink = [&](int a, int b) {
		problem.links.push_back({a, b});
		const auto & A = problem.VertexC[a];
		const auto & B = problem.VertexC[b];
		problem.linkLength.push_back(std::hypot(A[0] - B[0], A[1] - B[1]));
		return (int)problem.links.size() - 1;
	};
	for (int r = 0; r < rows; r++)
		for (int c = 0; c < cols; c++)
		{
			if (c + 1 < cols) addLink(id(r, c), id(r, c + 1));
			if (r + 1 < rows) addLink(id(r, c), id(r + 1, c));
			if (r + 1 < rows && c + 1 < cols)
			{
				const bool keep1 = uniform(rng) >= dropRate, keep2 = uniform(rng) >= dropRate;
				int d1 = keep1 ? addLink(id(r, c), id(r + 1, c + 1)) : -1;
				int d2 = keep2 ? addLink(id(r, c + 1), id(r + 1, c)) : -1;
				if (d1 >= 0 && d2 >= 0) problem.crossingPairs.push_back({d1, d2});
			}
		}
	problem.capacity = capacity;
	return problem;
}

// An OptiWindNet site of tests/instances with the given topology and capacity, unless the site has an inflow,
// which comes with the capacity it is quantized for
static Problem site(const std::string & name, Topology topology, int capacity = 0)
{
	Problem problem = testInstance(name);
	problem.topology = topology;
	if (problem.inflow.empty()) problem.capacity = capacity;
	return problem;
}

struct Result
{
	std::vector < std::vector < int > > groups;
	EvalIndiv eval;
	std::vector < std::pair < double, std::vector < int > > > pool;
	std::vector < std::vector < std::vector < int > > > poolGroups;
};

static Result solve(const Problem & problem, AlgorithmParameters ap, const std::vector < std::vector < std::vector < int > > > & initial = {})
{
	Params params(problem, ap, false);
	Genetic solver(params);
	for (const auto & groups : initial) solver.population.addIndividual(Individual(params, groups), false);
	solver.run();
	const Individual * best = solver.population.getBestFound();
	if (best == nullptr) throw std::runtime_error("no feasible solution");
	Result result{best->groups(params), best->eval, {}, {}};
	for (const PoolRecord & member : solver.population.getFeasiblePool())
	{
		result.pool.emplace_back(member.length, member.blockage);
		result.poolGroups.push_back(decodeGroupsFromLinkBits(params.d(), member.linkBits));
	}
	return result;
}

// Checks a solution against the problem from scratch, independently of the solver's evaluation
static double checkSolution(const Problem & problem, const std::vector < std::vector < int > > & groups)
{
	const int T = (int)problem.d2root.size();
	const int E = (int)problem.links.size();
	const std::set < int > unavailable(problem.unavailable.begin(), problem.unavailable.end());
	auto hasFeeder = [&](int t) { return !unavailable.contains(E + t); }; // single root
	std::map < std::pair < int, int >, int > linkOf;
	for (int e = 0; e < E; e++)
	{
		if (unavailable.contains(e)) continue;
		linkOf[{problem.links[e][0], problem.links[e][1]}] = e;
		linkOf[{problem.links[e][1], problem.links[e][0]}] = e;
	}
	std::vector < int > seen(T, 0);
	std::set < int > used;
	double length = 0.;
	for (const auto & group : groups)
	{
		CHECK(!group.empty());
		int load = 0;
		for (int k = 0; k < (int)group.size(); k++)
		{
			seen[group[k]]++;
			load += problem.inflow.empty() ? 1 : problem.inflow[group[k]];
			if (k > 0)
			{
				auto it = linkOf.find({group[k - 1], group[k]});
				CHECK(it != linkOf.end()); // only available inter-terminal links
				used.insert(it->second);
				length += problem.linkLength[it->second];
			}
		}
		CHECK(hasFeeder(group.front()));
		length += problem.d2root[group.front()];
		if (problem.topology == Topology::Ringed)
		{
			CHECK(hasFeeder(group.back()));
			length += problem.d2root[group.back()];
		}
		else if (problem.topology == Topology::Radial && group.size() > 1)
			CHECK(!hasFeeder(group.back()) || problem.d2root[group.front()] <= problem.d2root[group.back()]); // fed at the cheaper end
		const int groupCap = problem.topology == Topology::Ringed ? 2 * problem.capacity : problem.capacity;
		CHECK(load <= groupCap);
	}
	for (int t = 0; t < T; t++) CHECK(seen[t] == 1);
	const int nFeeders = (problem.topology == Topology::Ringed ? 2 : 1) * (int)groups.size();
	CHECK(nFeeders >= problem.feedersMin);
	CHECK(problem.feedersMax < 0 || nFeeders <= problem.feedersMax);
	for (const auto & pair : problem.crossingPairs)
		CHECK(!(used.contains(pair[0]) && used.contains(pair[1]))); // no crossings
	for (const auto & triple : problem.crossingTriples)
		CHECK(std::count_if(triple.begin(), triple.end(), [&](int e) { return e >= 0 && used.contains(e); }) <= 1);
	return length;
}

static void checkPool(const Result & result, int poolSize, int poolMaxDominators)
{
	CHECK(!result.pool.empty());
	CHECK((int)result.pool.size() <= poolSize);
	CHECK(std::fabs(result.pool[0].first - result.eval.length) < 1.e-6);
	for (size_t i = 0; i < result.pool.size(); i++)
	{
		if (i > 0) CHECK(result.pool[i - 1].first <= result.pool[i].first);
		int nDominating = 0;
		const double eps = 1.e-8 * std::max(1., result.eval.length);
		for (size_t j = 0; j < result.pool.size(); j++)
		{
			if (i == j || result.pool[j].first > result.pool[i].first + eps) continue;
			bool dom = true;
			for (size_t r = 0; r < result.pool[i].second.size(); r++)
				if (result.pool[j].second[r] > result.pool[i].second[r]) { dom = false; break; }
			if (dom) nDominating++;
		}
		CHECK(nDominating <= poolMaxDominators);
	}
}

// Moves the root of a grid problem to the given roots, at the end of VertexC
static void setRoots(Problem & problem, const std::vector < std::array < double, 2 > > & roots)
{
	const int T = (int)problem.d2root.size() / problem.nRoots;
	const int R = (int)roots.size();
	problem.nRoots = R;
	problem.VertexC.resize(T);
	problem.VertexC.insert(problem.VertexC.end(), roots.begin(), roots.end());
	problem.d2root.assign(size_t(T) * size_t(R), 0.);
	for (int t = 0; t < T; t++)
		for (int r = 0; r < R; r++)
			problem.d2root[size_t(t) * size_t(R) + size_t(r)] = std::hypot(
				problem.VertexC[t][0] - roots[r][0], problem.VertexC[t][1] - roots[r][1]);
}

// Checks the per-root bounds of a solution with unit inflows at two roots from scratch: the feeder links of each
// root, and whether its rings between the roots can open so that each root takes no more than its capacity.
// Each arm of a ring of n terminals holds at most capacity of them, so each root takes at least
// max(0, n - capacity), and the rest goes to either.
static void checkTwoRoots(const Problem & problem, const SolutionEntry & entry)
{
	const auto groups = entry.groups();
	const auto roots = entry.groupRoots();
	int feeders[2] = {0, 0};
	double fixed[2] = {0., 0.}, free = 0.;
	for (size_t g = 0; g < groups.size(); g++)
	{
		const int n = (int)groups[g].size();
		const RootPair rp = roots[g];
		feeders[rp.first]++;
		if (problem.topology == Topology::Radial) { fixed[rp.first] += n; continue; }
		feeders[rp.last]++;
		if (rp.first == rp.last) { fixed[rp.first] += n; continue; }
		const int least = std::max(0, n - problem.capacity);
		fixed[rp.first] += least;
		fixed[rp.last] += least;
		free += n - 2 * least;
	}
	double capacity[2];
	for (int r = 0; r < 2; r++)
	{
		CHECK(problem.rootFeedersMin.empty() || feeders[r] >= problem.rootFeedersMin[r]);
		CHECK(problem.rootFeedersMax.empty() || problem.rootFeedersMax[r] < 0 || feeders[r] <= problem.rootFeedersMax[r]);
		capacity[r] = (problem.rootCapacity.empty() || problem.rootCapacity[r] <= 0) ? 1.e9 : problem.rootCapacity[r];
		CHECK(fixed[r] <= capacity[r]);
	}
	CHECK(fixed[0] + fixed[1] + free <= capacity[0] + capacity[1]);
}

int main()
{
	AlgorithmParameters ap;
	ap.nIterNoImprovement = 2000;
	ap.maxRestarts = 0;
	ap.seed = 1;

	run("radial subtrees use only available inter-terminal links and do not cross", [&] {
		Problem problem = site("cazzaro_2022", Topology::Radial, 6);
		Result result = solve(problem, ap);
		const double length = checkSolution(problem, result.groups);
		CHECK(std::fabs(length - result.eval.length) < 1.e-6);
		CHECK(result.eval.isFeasible);
		checkPool(result, ap.poolSize, ap.poolMaxDominators);
		for (const auto & groups : result.poolGroups) checkSolution(problem, groups);
	});

	run("a pool allowing zero dominators keeps only undominated solutions", [&] {
		Problem problem = site("cazzaro_2022", Topology::Radial, 6);
		AlgorithmParameters ap2 = ap;
		ap2.poolMaxDominators = 0;
		Result result = solve(problem, ap2);
		checkPool(result, ap2.poolSize, ap2.poolMaxDominators);
		for (const auto & groups : result.poolGroups) checkSolution(problem, groups);
	});

	run("rings use only available inter-terminal links and do not cross", [&] {
		Problem problem = site("cazzaro_2022", Topology::Ringed, 4);
		Result result = solve(problem, ap);
		const double length = checkSolution(problem, result.groups);
		CHECK(std::fabs(length - result.eval.length) < 1.e-6);
		checkPool(result, ap.poolSize, ap.poolMaxDominators);
	});

	run("a ring of a single terminal pays two feeder links", [&] {
		Problem problem = grid(1, 3, 1., -10., Topology::Ringed, 1);
		problem.feedersMin = 6;
		Result result = solve(problem, ap);
		CHECK(result.groups.size() == 3);
		CHECK(std::fabs(result.eval.length - 2. * (problem.d2root[0] + problem.d2root[1] + problem.d2root[2])) < 1.e-6);
	});

	run("balanced loads with an exact feeder link count", [&] {
		Problem problem = site("toy", Topology::Radial, 5);
		problem.feedersMin = problem.feedersMax = 3;
		problem.balanced = true;
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		CHECK(result.groups.size() == 3);
		for (const auto & g : result.groups) CHECK(g.size() == 4);
	});

	run("feeder link count above the minimum", [&] {
		Problem problem = site("cazzaro_2022", Topology::Radial, 8);
		problem.feedersMin = 9; // two above the 7 that the capacity needs
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		CHECK(result.groups.size() >= 9);
	});

	run("unequal inflow", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = site("triborkum", topo);
			CHECK(!problem.inflow.empty());
			AlgorithmParameters ap2 = ap;
			ap2.nIterNoImprovement = 500;
			Result result = solve(problem, ap2);
			checkSolution(problem, result.groups);
		}
	});

	run("terminals without a feeder link are inside their subtrees", [&] {
		Problem problem = site("cazzaro_2022", Topology::Radial, 6);
		for (int t = 0; t < (int)problem.d2root.size(); t += 4) problem.unavailable.push_back((int)problem.links.size() + t);
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
	});

	run("an isolated terminal gets its own subtree", [&] {
		Problem problem = site("toy", Topology::Radial, 6);
		const int T = (int)problem.d2root.size();
		const auto root = problem.VertexC.back();
		problem.VertexC.insert(problem.VertexC.end() - 1, {root[0] + 10., root[1] + 10.});
		problem.d2root.push_back(std::hypot(10., 10.));
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		bool isAlone = false;
		for (const auto & group : result.groups) isAlone |= (group.size() == 1 && group[0] == T);
		CHECK(isAlone);
	});

	run("a larger site", [&] {
		Problem problem = site("triborkum", Topology::Radial);
		AlgorithmParameters ap2 = ap;
		ap2.nIterNoImprovement = 1000;
		Result result = solve(problem, ap2);
		checkSolution(problem, result.groups);
		checkPool(result, ap2.poolSize, ap2.poolMaxDominators);
		std::cout << "       length " << result.eval.length << ", " << result.groups.size() << " groups, pool of " << result.pool.size() << std::endl;
	});

	run("a warm start is validated", [&] {
		Problem problem = grid(2, 3, 1., -1., Topology::Radial, 3);
		Params params(problem, ap, false);
		Individual valid(params, {{0, 1, 2}, {3, 4, 5}});
		CHECK(valid.eval.isFeasible);
		bool thrown = false;
		try { Individual(params, {{0, 1, 2}, {3, 4}}); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown); // terminal 5 left out
		thrown = false;
		try { Individual(params, {{0, 1, 2, 3}, {4, 5}}); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown); // exceeds capacity 3
		Individual unavail(params, {{0, 2, 1}, {3, 4, 5}});
		CHECK(unavail.eval.nUnavailable == 1 && !unavail.eval.isFeasible && !unavail.eval.isSearchFeasible); // 0-2 is not an inter-terminal link, accepted for repair
		thrown = false;
		try { Individual(params, {{0, 4}, {1, 3}, {2, 5}}); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown); // the diagonals 0-4 and 1-3 cross
		Individual infeasible(params, {{0, 4}, {1, 3}, {2, 5}}, true);
		CHECK(infeasible.eval.nCrossings == 1 && !infeasible.eval.isFeasible);
		Result result = solve(problem, ap, {{{0, 1, 2}, {3, 4, 5}}});
		checkSolution(problem, result.groups);
	});

	run("unavailable terminal pairs count in the link bits of a topology", [&] {
		Problem problem = grid(2, 3, 1., -1., Topology::Radial, 3);
		Params params(problem, ap, false);
		// 0-2 and 3-5 are not inter-terminal links
		Individual a(params, {{0, 2, 1}, {3, 4, 5}});
		Individual swapped(params, {{3, 4, 5}, {0, 2, 1}});
		Individual otherLinks(params, {{2, 0, 1}, {3, 4, 5}});
		Individual otherPairs(params, {{0, 2, 1}, {3, 5, 4}});
		CHECK(a.eval.nUnavailable == 1 && otherPairs.eval.nUnavailable == 2);
		CHECK(a.linkBits.popcount == 6 && otherPairs.linkBits.popcount == 6); // T links in a radial topology
		CHECK(a.linkBits == swapped.linkBits && a.linkBits.hammingDistance(swapped.linkBits) == 0);
		CHECK(!(a.linkBits == otherLinks.linkBits) && a.linkBits.hammingDistance(otherLinks.linkBits) > 0);
		CHECK(!(a.linkBits == otherPairs.linkBits) && a.linkBits.unavailableSymmetricDifference(otherPairs.linkBits) == 1);
		const double distance = a.linkBits.normalizedDistance(otherPairs.linkBits);
		CHECK(distance > 0. && distance <= 1.);
		CHECK(std::fabs(distance - otherPairs.linkBits.normalizedDistance(a.linkBits)) < 1.e-12);
	});

	run("an initial solution with only crossings survives as the fallback", [&] {
		// Two groups of 2 can only pair the terminals by the links 0-2 and 1-3, which cross
		Problem problem;
		problem.topology = Topology::Radial;
		problem.VertexC = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {-1., 0.}};
		problem.d2root = {1., 1., 1., 1.};
		problem.links = {{0, 2}, {1, 3}};
		problem.linkLength = {1., 1.};
		problem.crossingPairs = {{0, 1}};
		problem.capacity = 2;
		problem.feedersMax = 2;
		AlgorithmParameters options = ap;
		options.timeLimit = 1.e-12;
		Params params(problem, options, false);
		Genetic solver(params);
		solver.population.addIndividual(Individual(params, {{0, 2}, {1, 3}}, true), false);
		solver.run();
		Individual * best = solver.population.resultCandidate();
		CHECK(best != nullptr);
		best->ensureCrossings(params);
		CHECK(!best->eval.isFeasible && best->eval.nCrossings == 1);
		CHECK(best->eval.nUnavailable == 0 && best->eval.loadViolation == 0.);
	});

	run("malformed problems are rejected", [&] {
		auto rejects = [&](const Problem & problem) {
			try { Params params(problem, ap, false); } catch (const std::invalid_argument &) { return true; }
			return false;
		};
		Problem base = grid(2, 2, 0.5, -1., Topology::Radial, 2);
		Problem p = base; p.links.push_back({0, 0}); p.linkLength.push_back(1.); CHECK(rejects(p));
		p = base; p.linkLength[0] = -1.; CHECK(rejects(p));
		p = base; p.linkLength[0] = -std::numeric_limits<double>::infinity(); CHECK(rejects(p));
		p = base; p.linkLength[0] = std::numeric_limits<double>::infinity(); CHECK(rejects(p));
		p = base; p.d2root[0] = std::numeric_limits<double>::infinity(); CHECK(rejects(p));
		p = base; p.unavailable = {-1}; CHECK(rejects(p));
		p = base; p.unavailable = {(int)base.links.size() + 4}; CHECK(rejects(p)); // past the last feeder link
		p = base; p.linkLength[0] = std::numeric_limits<double>::quiet_NaN(); CHECK(rejects(p));
		p = base; p.crossingPairs.push_back({0, 99}); CHECK(rejects(p));
		p = base; p.feedersMax = 1; CHECK(rejects(p)); // 4 terminals in one group of 2
		p = base; p.VertexC.pop_back(); CHECK(rejects(p));
		p = base; p.inflow = {1, 1, 3, 1}; CHECK(rejects(p)); // inflow above the group load
	});

	run("threaded solves produce valid feasible solutions", [&] {
		Problem problem = site("cazzaro_2022", Topology::Radial, 6);
		for (int threads : {2, 4})
		{
			AlgorithmParameters ap2 = ap;
			ap2.nIterNoImprovement = 500;
			ap2.nThreads = threads;
			Result res = solve(problem, ap2);
			checkSolution(problem, res.groups);
		}
	});

	run("a prepared problem owns immutable data across searches", [&] {
		Problem problem = grid(1, 7, 0., -1., Topology::Radial, 7);
		problem.links.clear();
		problem.linkLength.clear();
		problem.crossingPairs.clear();
		auto prepared = prepareProblem(problem);
		problem.d2root.assign(7, std::numeric_limits<double>::quiet_NaN());
		for (int threads : {1, 2})
		{
			AlgorithmParameters options = ap;
			options.nThreads = threads;
			options.nIterNoImprovement = 5;
			const auto result = solveProblem(prepared, options);
			CHECK(result.feasible && result.best.groups().size() == 7);
			CHECK(std::isfinite(result.best.length));
			CHECK(result.discoveryTime <= result.activeTime);
		}
	});

	run("weighted ring open point determines feasibility", [&] {
		Problem problem = grid(1, 3, 0., -1., Topology::Ringed, 3);
		problem.feedersMax = 2;
		problem.inflow = {2, 2, 2};
		Params params(problem, ap);
		Individual overloaded(params, std::vector < std::vector < int > >{{0, 1, 2}}, true);
		CHECK(!overloaded.eval.isFeasible && overloaded.eval.loadViolation == 1.);
		problem.inflow = {3, 1, 2};
		auto result = solveProblem(prepareProblem(problem), ap);
		CHECK(result.feasible);
		const auto groups = result.best.groups();
		const auto splits = result.best.ringSplits();
		CHECK(splits.size() == 1);
		int left = 0;
		for (int i = 0; i < splits.front(); ++i)
			left += problem.inflow[groups.front()[i]];
		CHECK(left == 3);
	});

	run("linkbits round-trip, warm start and validation", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = site("cazzaro_2022", topo, topo == Topology::Ringed ? 3 : 6);
			auto prepared = prepareProblem(problem);
			AlgorithmParameters options = ap;
			options.nIterNoImprovement = 400;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(!result.best.linkBits.empty());
			CHECK(result.best.blockage.size() == 1);
			CHECK(result.best.nLinkBits == prepared->nLinkBits);
			CHECK(result.nRestarts == 0 && result.discoveryRestart == 0);
			CHECK(result.discoveryIter >= 0 && result.discoveryIter <= result.nIterations);
			const auto decoded = result.best.groups();
			CHECK(result.best.ringSplits().size() == (topo == Topology::Ringed ? decoded.size() : 0));
			const double len = checkSolution(problem, decoded);
			CHECK(std::fabs(len - result.best.length) < 1.e-6);

			// Warm-start from packed linkbits
			auto warm = solveProblem(prepared, options, {result.best.linkBits});
			CHECK(warm.feasible);
			CHECK(warm.best.length <= result.best.length + 1.e-6);

			// Reject malformed linkbits (wrong byte count / non-zero padding), naming the initial solution
			bool thrown = false;
			try { solveProblem(prepared, options, {result.best.linkBits, {0xFF}}); }
			catch (const InitialSolutionError & e) { thrown = std::string(e.what()).starts_with("initial_linkbits[1]: "); }
			CHECK(thrown);

			// Invalid options are not blamed on a valid initial solution
			AlgorithmParameters bad = options;
			bad.timeLimit = -1.;
			bool blamedInitial = false;
			thrown = false;
			try { solveProblem(prepared, bad, {result.best.linkBits}); }
			catch (const InitialSolutionError &) { blamedInitial = true; }
			catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown && !blamedInitial);
		}
	});

	run("crossing triples count a crossing for each two of their links used", [&] {
		// The cell diagonals of a grid cross in pairs; three triples, one with a missing member, join links that
		// stand in for diagonals across the sides of a triangle
		Problem problem = grid(3, 6, 2.5, -1., Topology::Radial, 6, 0.);
		auto linkOf = [&](int a, int b) {
			for (int e = 0; e < (int)problem.links.size(); e++)
				if ((problem.links[e][0] == a && problem.links[e][1] == b) || (problem.links[e][0] == b && problem.links[e][1] == a)) return e;
			throw std::logic_error("no such link");
		};
		// Horizontal links of the first two rows: h[r][c] joins (r, c) and (r, c + 1)
		auto h = [&](int r, int c) { return linkOf(r * 6 + c, r * 6 + c + 1); };
		problem.crossingTriples = {{h(0, 0), h(0, 1), h(0, 2)}, {h(0, 2), h(0, 3), h(0, 4)}, {h(1, 1), -1, h(1, 3)}};
		auto prepared = prepareProblem(problem);
		CHECK(prepared->linkTriples[h(0, 2)] == (std::array < int, 2 >{0, 1}));
		CHECK(prepared->triples[2] == (std::array < int, 3 >{h(1, 1), h(1, 3), -1}));
		CHECK(prepared->isCrossing(h(0, 0), h(0, 2)) && prepared->isCrossing(h(0, 2), h(0, 4)) && !prepared->isCrossing(h(0, 0), h(0, 4)));

		// Pairs of the problem, expanded from its pairs and triples, for a count from scratch
		std::vector < std::array < int, 2 > > expanded = problem.crossingPairs;
		for (const auto & triple : problem.crossingTriples)
			for (int a = 0; a < 3; a++)
				for (int b = a + 1; b < 3; b++)
					if (triple[a] >= 0 && triple[b] >= 0) expanded.push_back({triple[a], triple[b]});
		Params params(prepared, ap);
		auto expected = [&](const std::vector < std::vector < int > > & groups) {
			std::set < int > used;
			for (const auto & g : groups)
				for (size_t k = 1; k < g.size(); k++)
				{
					const int e = params.pairLink(g[k - 1] + 1, g[k] + 1);
					if (e >= 0) used.insert(e);
				}
			int count = 0;
			for (auto [e, f] : expanded) count += used.contains(e) && used.contains(f);
			return count;
		};

		// Rows as groups use every horizontal link: 3 crossings in each full triple, 1 in the one of two
		const std::vector < std::vector < int > > rows = {{0, 1, 2, 3, 4, 5}, {6, 7, 8, 9, 10, 11}, {12, 13, 14, 15, 16, 17}};
		Individual byRows(params, rows, true);
		CHECK(byRows.eval.nCrossings == 7 && expected(rows) == 7);

		// Random solutions: the linkBits count of the search-feasible ones, the deferred count of the others,
		// on the grid and on the sites, whose triples are the diagonals across the sides of a triangle
		auto checkRandom = [&](Params & params, const std::vector < std::array < int, 2 > > & pairs) {
			for (int trial = 0; trial < 50; trial++)
			{
				Individual indiv(params);
				Pricing pricing(params.d());
				Split split(params, pricing);
				split.generalSplit(indiv, params.maxGroups, params.ran, true);
				indiv.evaluateCompleteCost(params);
				std::set < int > used;
				for (const auto & g : indiv.groups(params))
					for (size_t k = 1; k < g.size(); k++)
					{
						const int e = params.pairLink(g[k - 1] + 1, g[k] + 1);
						if (e >= 0) used.insert(e);
					}
				int count = 0;
				for (auto [e, f] : pairs) count += used.contains(e) && used.contains(f);
				CHECK(indiv.ensureCrossings(params) == count);
			}
		};
		checkRandom(params, expanded);
		for (const std::string & name : testInstanceNames())
		{
			Problem instance = site(name, Topology::Radial, 6);
			std::vector < std::array < int, 2 > > instancePairs = instance.crossingPairs;
			for (const auto & triple : instance.crossingTriples)
				for (int a = 0; a < 3; a++)
					for (int b = a + 1; b < 3; b++)
						if (triple[a] >= 0 && triple[b] >= 0) instancePairs.push_back({triple[a], triple[b]});
			Params instanceParams(prepareProblem(instance), ap);
			checkRandom(instanceParams, instancePairs);
		}

		// The structure OptiWindNet guarantees is required
		auto rejects = [&](const Problem & p) {
			try { prepareProblem(p); } catch (const std::invalid_argument &) { return true; }
			return false;
		};
		const int d = problem.crossingPairs[0][0];
		Problem p = problem; p.crossingPairs.push_back({d, h(2, 0)}); CHECK(rejects(p)); // d in two pairs
		p = problem; p.crossingTriples.push_back({h(0, 2), h(2, 2), -1}); CHECK(rejects(p)); // in three triples
		p = problem; p.crossingTriples.push_back({h(0, 0), h(0, 1), -1}); CHECK(rejects(p)); // crossing twice
		p = problem; p.crossingTriples.push_back({d, problem.crossingPairs[0][1], -1}); CHECK(rejects(p)); // pair and triple
		p = problem; p.crossingTriples.push_back({h(2, 0), -1, -1}); CHECK(rejects(p)); // a single link
		p = problem; p.crossingTriples.push_back({h(2, 0), h(2, 0), h(2, 1)}); CHECK(rejects(p)); // repeated link
		p = problem; p.crossingPairs.push_back({0, 999}); CHECK(rejects(p)); // unknown link
	});

	run("multi-root radial and ringed routing with LinkBits round-trip", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = site("neart", topo, 6);
			const int T = (int)problem.d2root.size() / 2;
			auto prepared = prepareProblem(problem);
			CHECK(prepared->nRoots == 2);
			CHECK(prepared->nLinkBits == (int)problem.links.size() + T * 2);
			AlgorithmParameters options = ap;
			options.nIterNoImprovement = 400;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(!result.best.linkBits.empty());
			CHECK(result.best.blockage.size() == 2);
			const auto groups = result.best.groups();
			const auto roots = result.best.groupRoots();
			CHECK(groups.size() == roots.size());
			bool saw0 = false, saw1 = false;
			for (RootPair pair : roots)
				for (int r : {pair.first, pair.last})
				{
					CHECK(r == 0 || r == 1);
					if (r == 0) saw0 = true;
					if (r == 1) saw1 = true;
				}
			CHECK(saw0 && saw1);

			// Warm-start round-trip via multi-root LinkBits and multi-threaded feasibility
			auto warm = solveProblem(prepared, options, {result.best.linkBits});
			CHECK(warm.feasible);
			CHECK(warm.best.length <= result.best.length + 1.e-6);

			for (int threads : {2, 4})
			{
				AlgorithmParameters par = options;
				par.nThreads = threads;
				auto r = solveProblem(prepared, par);
				CHECK(r.feasible);
				CHECK(r.crossings == 0);
			}
		}
	});

	run("multi-root per-root feeder link count and substation capacity bounds", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = site("neart", topo, 6);
			// Force an asymmetric split of the 54 terminals: root 0 gets at most 4 feeder links and 20 terminals, root 1 at
			// least 4 feeder links
			problem.rootFeedersMax = {4, -1};
			problem.rootFeedersMin = {0, 4};
			problem.rootCapacity = {20, 54};
			auto prepared = prepareProblem(problem);
			CHECK(prepared->hasRootBounds);
			AlgorithmParameters options = ap;
			options.nIterNoImprovement = 600;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(result.best.blockage.size() == 2);
			CHECK(result.rootFeedersViolation == 0);
			CHECK(result.rootLoadViolation < 1.e-6);
			checkTwoRoots(problem, result.best);
		}

		// A single root's feeder link bounds bound the number of groups: a ring has two feeder links
		Problem single = grid(4, 6, -1.5, 1.5, Topology::Ringed, 6, 0.2);
		single.rootFeedersMin = {3};
		single.rootFeedersMax = {5};
		auto prepared = prepareProblem(single);
		CHECK(prepared->groupsMin == 2 && prepared->maxGroups == 2 && !prepared->hasRootBounds);

		// So do the feeder link bounds over all roots, an odd minimum rounding up and an odd maximum down
		Problem ringed = grid(4, 6, -1.5, 1.5, Topology::Ringed, 6, 0.2);
		ringed.feedersMin = 5;
		ringed.feedersMax = 7;
		prepared = prepareProblem(ringed);
		CHECK(prepared->groupsMin == 3 && prepared->maxGroups == 3);
		ringed.feedersMax = 5; // no even count within [5, 5]
		bool thrown = false;
		try { prepareProblem(ringed); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown);

		// With two roots, the sums of the per-root bounds bound the feeder links over all roots
		Problem two = grid(4, 6, -1.5, 1.5, Topology::Ringed, 6, 0.2);
		{
			const int T = 4 * 6;
			two.nRoots = 2;
			two.VertexC.resize(T + 2);
			two.VertexC[T] = {-1.5, 1.5};
			two.VertexC[T + 1] = {6.5, 1.5};
			two.d2root.resize(size_t(T) * 2);
			for (int t = 0; t < T; ++t)
				for (int r = 0; r < 2; ++r)
					two.d2root[size_t(t) * 2 + size_t(r)] = std::hypot(
						two.VertexC[t][0] - two.VertexC[T + r][0], two.VertexC[t][1] - two.VertexC[T + r][1]);
		}
		auto rejects = [](const Problem & problem) {
			try { prepareProblem(problem); } catch (const std::invalid_argument &) { return true; }
			return false;
		};
		two.rootFeedersMin = {1, 2};
		two.rootFeedersMax = {3, 4};
		prepared = prepareProblem(two);
		// A ring between the roots gives each one feeder link, so odd per-root bounds stand; their sums [3, 7] round to [4, 6]
		CHECK(prepared->ringsBetweenRoots && prepared->rootFeedersMin == std::vector<int>({1, 2}));
		CHECK(prepared->rootFeedersMax == std::vector<int>({3, 4}));
		CHECK(prepared->groupsMin == 2 && prepared->maxGroups == 3);
		two.feedersMin = 8; // more than the 7 of the per-root maximums
		CHECK(rejects(two));
		two.feedersMin = 0;

		// With unequal inflows and root capacities, rings stay at one root, which takes both their feeder links
		two.inflow.assign(size_t(4 * 6), 1);
		two.inflow[0] = 2;
		two.rootCapacity = {20, 20};
		prepared = prepareProblem(two);
		CHECK(!prepared->ringsBetweenRoots);
		CHECK(prepared->rootFeedersMin == std::vector<int>({2, 2}) && prepared->rootFeedersMax == std::vector<int>({2, 4}));
		CHECK(prepared->groupsMin == 2 && prepared->maxGroups == 3);
		two.rootFeedersMin = {1, 0};
		two.rootFeedersMax = {1, -1}; // no even count within [1, 1]
		CHECK(rejects(two));
	});

	run("a ring may connect two roots, the link between them being implicit", [&] {
		// A row of 6 terminals between two roots: the ring from one root along the row to the other is 7 long,
		// against 12 for the best rings at a single root
		Problem problem = grid(1, 6, -1., 0., Topology::Ringed, 3);
		setRoots(problem, {{-1., 0.}, {6., 0.}});
		auto result = solveProblem(prepareProblem(problem), ap);
		CHECK(result.feasible);
		CHECK(std::fabs(result.best.length - 7.) < 1.e-9);
		CHECK(result.best.groups() == std::vector < std::vector < int > >({{0, 1, 2, 3, 4, 5}}));
		CHECK(result.best.groupRoots() == std::vector < RootPair >({{0, 1}}));

		// The ring meets per-root bounds of a feeder link and 3 terminals at each root
		problem.rootFeedersMax = {1, 1};
		problem.rootCapacity = {3, 3};
		auto bounded = solveProblem(prepareProblem(problem), ap);
		CHECK(bounded.feasible);
		CHECK(std::fabs(bounded.best.length - 7.) < 1.e-9);
		CHECK(bounded.best.groupRoots() == std::vector < RootPair >({{0, 1}}));

		// Without feeder links at root 0, the ring goes back to root 1
		problem.rootFeedersMax = {0, -1};
		problem.rootCapacity.clear();
		auto single = solveProblem(prepareProblem(problem), ap);
		CHECK(single.feasible);
		CHECK(std::fabs(single.best.length - 12.) < 1.e-9);
		for (RootPair r : single.best.groupRoots()) CHECK(r == RootPair({1, 1}));

		// With room for 2 terminals at root 0, a ring between the roots holds 5 terminals at most, 2 on the arm of
		// root 0 and 3 on that of root 1: 7 long, with 2 for terminal 5 alone at root 1
		problem.rootFeedersMax.clear();
		problem.rootCapacity = {2, -1};
		auto capped = solveProblem(prepareProblem(problem), ap);
		CHECK(capped.feasible);
		CHECK(std::fabs(capped.best.length - 9.) < 1.e-9);
		checkTwoRoots(problem, capped.best);
		// The ring of 5 opens off-balance, after its second terminal, for root 0 to take only 2
		CHECK(capped.best.groups() == std::vector < std::vector < int > >({{0, 1, 2, 3, 4}, {5}}));
		CHECK(capped.best.ringSplits() == std::vector < int >({2, 1}));
		CHECK(result.best.ringSplits() == std::vector < int >({3})); // Balanced without root capacities

		// With unequal inflows, root capacities keep each ring at a single root
		problem.inflow = {1, 2, 1, 1, 1, 1};
		problem.rootCapacity = {7, 7};
		auto prepared = prepareProblem(problem);
		CHECK(!prepared->ringsBetweenRoots);
		auto weighted = solveProblem(prepared, ap);
		CHECK(weighted.feasible);
		for (RootPair r : weighted.best.groupRoots()) CHECK(r.first == r.last);
		bool thrown = false;
		try { solveProblem(prepared, ap, {result.best.linkBits}); }
		catch (const InitialSolutionError &) { thrown = true; }
		CHECK(thrown);
		problem.rootCapacity.clear();
		problem.rootFeedersMax = {2, 2};
		CHECK(prepareProblem(problem)->ringsBetweenRoots);
	});

	run("the free load of rings between two roots goes to the spare capacity of those roots only", [&] {
		// A ring of 4 terminals from root 0 to root 1, and a ring of 2 at root 1: each arm holds at most 3
		// terminals, so roots 0 and 1 take at least 1 each of the first ring, and 2 are free
		Problem problem = grid(1, 6, -1., 0., Topology::Ringed, 3);
		setRoots(problem, {{-1., 0.}, {6., 0.}, {2.5, 5.}});
		auto overflow = [&](std::vector < int > capacities) {
			problem.rootCapacity = std::move(capacities);
			Params params(problem, ap);
			const int E = params.d().nLinks, R = 3;
			LinkBits bits;
			bits.reset(params.d().nLinkBits);
			for (int e : {0, 1, 2, 4}) bits.set(e); // Links t - (t + 1)
			for (auto [t, r] : {std::pair{0, 0}, {3, 1}, {4, 1}, {5, 1}}) bits.set(E + t * R + r);
			bits.finalize();
			const auto packed = bits.packBigEndian();
			return Individual(params, packed, true).eval.rootLoadViolation;
		};
		CHECK(overflow({3, 3, 10}) == 0.);
		CHECK(overflow({2, 2, 10}) == 2.);	// 6 terminals for 4 at roots 0 and 1, whatever root 2 has to spare
		CHECK(overflow({1, 2, 10}) == 3.);
		CHECK(overflow({1, 5, 10}) == 0.);	// The free terminals all go to root 1
	});

	run("an odd ring at a single root opens at the longer middle link, as in OptiWindNet", [&] {
		// Rings of 5 terminals at the given x: terminal 2 is in the middle, between two equally balanced splits
		auto split = [&](const std::vector < double > & x) {
			Problem problem = grid(1, 5, 2., -1., Topology::Ringed, 3);
			for (int t = 0; t < 5; t++) problem.VertexC[t] = {x[t], 0.};
			for (size_t e = 0; e < problem.links.size(); e++)
				problem.linkLength[e] = std::fabs(x[problem.links[e][0]] - x[problem.links[e][1]]);
			return computeRingSplits(*prepareProblem(problem), {{0, 1, 2, 3, 4}}).front();
		};
		CHECK(split({0., 1., 2., 4., 5.}) == 3);		// The link after terminal 2 is the longer
		CHECK(split({0., 1., 2.5, 3.5, 4.5}) == 2);	// The link before it is the longer
		CHECK(split({0., 1., 2., 3., 4.}) == 3);		// Equally long: terminal 2 stays on the first arm
	});

	run("ring splits open rings between two roots where root capacities need them to", [&] {
		// Rings of 4 terminals from root 0 to root 1, and from root 1 to root 2, each balanced at 2 and 2: root 0
		// has room for 1, root 1 for 4, so the first ring moves a terminal to root 1, which passes one on to root 2
		Problem problem = grid(1, 8, -1., 0., Topology::Ringed, 3);
		setRoots(problem, {{-1., 0.}, {3.5, 3.}, {8., 0.}});
		problem.rootCapacity = {1, 4, 10};
		const auto prepared = prepareProblem(problem);
		const std::vector < std::vector < int > > groups = {{0, 1, 2, 3}, {4, 5, 6, 7}};
		const std::vector < RootPair > roots = {{0, 1}, {1, 2}};
		CHECK(computeRingSplits(*prepared, groups, roots) == std::vector < int >({1, 1}));
		// Root 1 with room for 3 only: the rings already leave it as few terminals as they can, with root 0 full,
		// and it keeps one too many
		problem.rootCapacity = {1, 3, 10};
		CHECK(computeRingSplits(*prepareProblem(problem), groups, roots) == std::vector < int >({1, 1}));
	});

	run("linkbits of rings between two roots", [&] {
		Problem problem = grid(1, 3, -1., 0., Topology::Ringed, 3);
		setRoots(problem, {{-1., 0.}, {3., 0.}});
		auto prepared = prepareProblem(problem);
		const int E = prepared->nLinks, R = 2;
		auto encode = [&](const std::vector < int > & links, const std::vector < std::pair < int, int > > & feeders) {
			LinkBits bits;
			bits.reset(prepared->nLinkBits);
			for (int e : links) bits.set(e);
			for (auto [t, r] : feeders) bits.set(E + t * R + r);
			bits.finalize();
			return bits;
		};
		const int link01 = prepared->pairLink[1 * 4 + 2], link12 = prepared->pairLink[2 * 4 + 3];
		// Terminal 0 alone between roots 0 and 1, and the ring 1-2 from root 1 to root 0
		std::vector < RootPair > roots;
		const auto groups = decodeGroupsFromLinkBits(*prepared, encode({link12}, {{0, 0}, {0, 1}, {1, 1}, {2, 0}}), &roots);
		CHECK(groups == std::vector < std::vector < int > >({{0}, {1, 2}}));
		CHECK(roots == std::vector < RootPair >({{0, 1}, {1, 0}}));

		// The ring 0-1-2 from root 0 to root 1, each end at its nearest root, round-trips
		const auto packed = encode({link01, link12}, {{0, 0}, {2, 1}}).packBigEndian();
		Params params(prepared, ap);
		Individual decoded(params, packed);
		CHECK(std::fabs(decoded.eval.length - 4.) < 1.e-9);
		CHECK(decoded.linkBits.packBigEndian() == packed);

		// An end of a longer ring cannot have two feeder links
		for (int end : {0, 2})
		{
			bool thrown = false;
			try { decodeGroupsFromLinkBits(*prepared, encode({link01, link12}, {{end, 0}, {end, 1}, {2 - end, 0}})); }
			catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
	});

	run("maxIter budget, restarts, termination reasons and parameter validation", [&] {
		Problem problem = site("toy", Topology::Radial, 4);
		auto prepared = prepareProblem(problem);

		// Validation rejects nIterNoImprovement < 1 and maxIter < 0
		{
			AlgorithmParameters bad = ap;
			bad.nIterNoImprovement = 0;
			bool thrown = false;
			try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
		{
			AlgorithmParameters bad = ap;
			bad.maxIter = -1;
			bool thrown = false;
			try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
		for (double badTol : {-1.e-6, 1., 2., std::numeric_limits<double>::quiet_NaN()})
		{
			AlgorithmParameters bad = ap;
			bad.minRelImprovement = badTol;
			bool thrown = false;
			try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
		{
			AlgorithmParameters bad = ap;
			bad.maxRestarts = -2;
			bool thrown = false;
			try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
		{
			AlgorithmParameters bad = ap;
			bad.maxRestarts = -1;
			bad.maxIter = 0;
			bad.timeLimit = 0.;
			bool thrown = false;
			try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}

		// Stagnation stop with maxRestarts = 0 (even with a safety maxIter cap) reports "no_improvement"
		{
			AlgorithmParameters opts = ap;
			opts.nIterNoImprovement = 50;
			opts.maxRestarts = 0;
			opts.maxIter = 10000;
			opts.timeLimit = 0.;
			auto r = solveProblem(prepared, opts);
			CHECK(r.termination == "no_improvement");
		}

		// Finite maxRestarts = 2 performs exactly 2 resets then stops with "no_improvement"
		for (int threads : {1, 2})
		{
			AlgorithmParameters opts = ap;
			opts.nIterNoImprovement = 80;
			opts.maxRestarts = 2;
			opts.maxIter = 0;
			opts.timeLimit = 0.;
			opts.nThreads = threads;
			std::ostringstream log;
			auto r = solveProblem(prepared, opts, {}, true, log);
			CHECK(r.feasible);
			CHECK(r.termination == "no_improvement");
			const std::string text = log.str();
			int resets = 0;
			for (size_t pos = 0; (pos = text.find("RESET: CREATING A NEW POPULATION", pos)) != std::string::npos; pos += 1)
				resets++;
			CHECK(resets == 2);
			CHECK(r.nRestarts == 2 && r.discoveryRestart <= 2);
			CHECK(r.nIterations >= 3 * opts.nIterNoImprovement);
		}

		// Total iteration budget with default unlimited restarts triggers resets and stops with "iteration_limit"
		{
			AlgorithmParameters opts = ap;
			opts.nIterNoImprovement = 150;
			opts.maxRestarts = -1;
			opts.maxIter = 500;
			opts.timeLimit = 0.;
			std::ostringstream log;
			auto r = solveProblem(prepared, opts, {}, true, log);
			CHECK(r.feasible);
			CHECK(r.termination == "iteration_limit");
			CHECK(log.str().find("RESET: CREATING A NEW POPULATION") != std::string::npos);
			CHECK(log.str().find("FINISHED AFTER 500 ITERATIONS") != std::string::npos);
			CHECK(r.nIterations == 500 && r.nRestarts > 0);
			CHECK(r.discoveryRestart <= r.nRestarts && r.discoveryIter <= r.nIterations);
		}

		// Multi-threaded determinism under maxIter with restarts
		{
			for (int threads : {2, 4})
			{
				AlgorithmParameters par = ap;
				par.nIterNoImprovement = 150;
				par.maxRestarts = -1;
				par.maxIter = 500;
				par.timeLimit = 0.;
				par.nThreads = threads;
				auto r = solveProblem(prepared, par);
				CHECK(r.feasible);
				CHECK(r.termination == "iteration_limit");
				CHECK(r.nIterations == 500 && r.nRestarts > 0 && r.discoveryRestart <= r.nRestarts);
			}
		}
	});

	run("autotune sizes the population for the budget, and a time limit bounds active solve time", [&] {
		auto prepared = prepareProblem(site("toy", Topology::Radial, 4));
		AlgorithmParameters opts = ap;
		opts.maxRestarts = -1;
		opts.timeLimit = 0.;
		// An iteration budget alone decides before the initial population, from the budget only
		const std::pair < int, std::string > levels[] = {{300, "short"}, {1500, "medium"}, {3000, "long"}};
		for (const auto & [iterations, level] : levels)
		{
			opts.maxIter = iterations;
			auto r = solveProblem(prepared, opts);
			CHECK(r.feasible && r.tuning == level && r.nIterations == iterations);
		}
		opts.maxIter = 300;
		opts.autotune = false;
		CHECK(solveProblem(prepared, opts).tuning == "off");
		// Without a budget, the population keeps its size
		opts = ap;
		CHECK(solveProblem(prepared, opts).tuning == "long");

		// On an idle machine active solve time equals wall-clock time; it never exceeds it by more than a
		// clock tick (Windows samples thread times every 15.6 ms)
		for (int threads : {1, 2})
		{
			opts = ap;
			opts.nIterNoImprovement = 1000000000;
			opts.timeLimit = 0.2;
			opts.nThreads = threads;
			const auto wallStart = std::chrono::steady_clock::now();
			auto r = solveProblem(prepared, opts);
			const double wallElapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - wallStart).count();
			CHECK(r.feasible && r.termination == "time_limit");
			CHECK(r.activeTime >= opts.timeLimit && r.activeTime <= wallElapsed + 0.05);
			CHECK(wallElapsed < 2.);
			CHECK(r.tuning != "off" && r.tuning != "pending");
		}
	});

	run("scale-free tolerances produce identical lengths across coordinate scales", [&] {
		// Scales by powers of two leave the inputs exact, so a search whose tolerances follow the scale of the
		// lengths takes the same path at every scale (other scales round the inputs, which can break near ties
		// otherwise)
		Problem base = site("cazzaro_2022", Topology::Radial, 6);
		AlgorithmParameters scAp = ap;
		scAp.maxIter = 400;
		scAp.maxRestarts = 0;
		scAp.seed = 7;
		Result ref = solve(base, scAp);
		CHECK(ref.eval.isFeasible);
		for (double scale : {std::ldexp(1., -14), std::ldexp(1., 20)})
		{
			Problem scaled = base;
			for (auto & pt : scaled.VertexC) { pt[0] *= scale; pt[1] *= scale; }
			for (double & d : scaled.d2root) d *= scale;
			for (double & l : scaled.linkLength) l *= scale;
			Result res = solve(scaled, scAp);
			CHECK(res.eval.isFeasible);
			CHECK(res.eval.length / scale == ref.eval.length);
		}
	});

	run("unavailable inter-terminal links match dropping them and repair warm starts using them", [&] {
		Problem base = site("cazzaro_2022", Topology::Radial, 6);
		// Pick a threshold that drops a substantial subset of links while keeping the instance feasible
		std::vector < double > sortedLens = base.linkLength;
		std::ranges::sort(sortedLens);
		const double ub = sortedLens[sortedLens.size() * 7 / 10];

		// Variant A: mark links above ub unavailable too, keeping all canonical links and crossings
		const int E = (int)base.links.size();
		const std::set < int > baseUnavailable(base.unavailable.begin(), base.unavailable.end());
		Problem withUnav = base;
		for (int e = 0; e < E; e++)
			if (base.linkLength[e] > ub && !baseUnavailable.contains(e)) withUnav.unavailable.push_back(e);
		CHECK(withUnav.unavailable.size() > base.unavailable.size());

		// Variant B: drop the unavailable links and those above ub, renumbering crossings and unavailable feeder links
		Problem dropped = base;
		dropped.links.clear();
		dropped.linkLength.clear();
		dropped.unavailable.clear();
		dropped.crossingPairs.clear();
		dropped.crossingTriples.clear();
		std::vector < int > localId(base.links.size(), -1);
		for (size_t e = 0; e < base.links.size(); e++)
		{
			if (base.linkLength[e] > ub || baseUnavailable.contains((int)e)) continue;
			localId[e] = (int)dropped.links.size();
			dropped.links.push_back(base.links[e]);
			dropped.linkLength.push_back(base.linkLength[e]);
		}
		for (const auto & pr : base.crossingPairs)
			if (localId[pr[0]] >= 0 && localId[pr[1]] >= 0)
				dropped.crossingPairs.push_back({localId[pr[0]], localId[pr[1]]});
		for (const auto & tr : base.crossingTriples)
		{
			std::array < int, 3 > kept = {-1, -1, -1};
			int n = 0;
			for (int e : tr) if (e >= 0 && localId[e] >= 0) kept[n++] = localId[e];
			if (n >= 2) dropped.crossingTriples.push_back(kept);
		}
		for (int k : base.unavailable)
			if (k >= E) dropped.unavailable.push_back((int)dropped.links.size() + k - E);

		AlgorithmParameters unavAp = ap;
		unavAp.maxIter = 300;
		unavAp.maxRestarts = 0;
		unavAp.seed = 42;
		auto prepUnav = prepareProblem(withUnav);
		auto prepDrop = prepareProblem(dropped);
		CHECK(prepUnav->nLinks == (int)base.links.size());
		CHECK(prepUnav->nAvailableLinks == prepDrop->nLinks);
		CHECK(prepUnav->neighbors == prepDrop->neighbors);
		CHECK(prepUnav->maxLength == prepDrop->maxLength);
		CHECK(prepUnav->hasCrossings == prepDrop->hasCrossings);

		// Unavailable links are priced at their lengths, the pairs of dropped links at the straight line: the two
		// searches differ, but neither uses an unavailable link
		auto resUnav = solveProblem(prepUnav, unavAp);
		auto resDrop = solveProblem(prepDrop, unavAp);
		CHECK(resUnav.feasible && resDrop.feasible);
		checkSolution(withUnav, resUnav.best.groups());
		checkSolution(dropped, resDrop.best.groups());

		// A warm start using an unavailable link is accepted into the infeasible subpopulation and repaired immediately
		auto resBase = solveProblem(prepareProblem(base), unavAp);
		CHECK(resBase.feasible);
		auto resWarm = solveProblem(prepUnav, unavAp, {resBase.best.linkBits});
		CHECK(resWarm.feasible && resWarm.unavailable == 0 && resWarm.crossings == 0);
		checkSolution(withUnav, resWarm.best.groups());

		// If the only link of a 2-terminal problem is unavailable, the warm start is accepted and repaired into two singletons
		Problem tiny = grid(1, 2, 0., -1., Topology::Radial, 2);
		auto prepTinyAll = prepareProblem(tiny);
		auto resTinyAll = solveProblem(prepTinyAll, unavAp);
		CHECK(resTinyAll.feasible && resTinyAll.best.groups().size() == 1);
		tiny.unavailable = {0};
		auto prepTinyUnav = prepareProblem(tiny);
		const LinkBits bits = LinkBits::unpackBigEndian(resTinyAll.best.linkBits, prepTinyUnav->nLinkBits);
		CHECK(decodeGroupsFromLinkBits(*prepTinyUnav, bits).size() == 1);
		auto resTinyRepaired = solveProblem(prepTinyUnav, unavAp, {resTinyAll.best.linkBits});
		CHECK(resTinyRepaired.feasible && resTinyRepaired.unavailable == 0);
		CHECK(resTinyRepaired.best.groups().size() == 2);

		// When no feasible repair exists (feedersMax=1 forces using the unavailable link), it is never reported as feasible
		tiny.feedersMax = 1;
		auto resTinyUnfeas = solveProblem(prepareProblem(tiny), unavAp, {resTinyAll.best.linkBits});
		CHECK(!resTinyUnfeas.feasible && resTinyUnfeas.unavailable > 0);
	});

	run("geometric inter-terminal link blockmap and target overrides", [&] {
		// Root 0 at (0, 0); link (0, 1) from (-1, 1) to (1, 1) blocks terminal 2 at (0, 2)
		// and link (3, 4) across the +-pi wrap at (-1, -1) to (-1, 0.5) blocks terminal 5 at (-2, 0).
		std::vector < std::array < double, 2 > > vc = {
			{-1., 1.}, {1., 1.}, {0., 2.}, {-1., -1.}, {-1., 0.5}, {-2., 0.}, {0., 0.},
		};
		std::vector < std::array < int, 2 > > links = {{0, 1}, {3, 4}};
		BlockmapInput in{.nTerminals = 6, .nRoots = 1, .vertexC = vc, .links = links};

		std::vector < uint64_t > words;
		CHECK(computeLinkBlockmapWords(in, words) == 1);
		CHECK(words.size() == 2);
		CHECK(words[0] == (1ULL << 2));
		CHECK(words[1] == (1ULL << 5));

		std::vector < uint8_t > bytes;
		CHECK(computeLinkBlockmapBytes(in, bytes) == 1);
		CHECK(bytes.size() == 2);
		CHECK(bytes[0] == uint8_t(0x80u >> 2));
		CHECK(bytes[1] == uint8_t(0x80u >> 5));

		// Drop terminal 2 (-1) and point terminals 0 and 1 to shared bend (0, 3), an extra row before the root
		std::vector < std::array < double, 2 > > vcBend = vc;
		vcBend.insert(vcBend.end() - 1, {0., 3.});
		std::vector < int > targets = {6, 6, -1, 3, 4, 5};
		in.vertexC = vcBend;
		in.blockageTargets = targets;
		CHECK(computeLinkBlockmapWords(in, words) == 1);
		CHECK(words[0] == ((1ULL << 0) | (1ULL << 1)));
		CHECK(words[1] == (1ULL << 5));
	});

	run("blockage counts only terminals incident on feeder links", [&] {
		// Root 0 at (0, 0); link (0, 1) blocks both terminal 2 and terminal 3 w.r.t. root 0.
		// In group {2, 3}, radial feeds only terminal 2 (blockage 1), while ringed feeds both 2 and 3 (blockage 2).
		auto makeProb = [&](Topology topo) {
			Problem p;
			p.topology = topo;
			p.nRoots = 1;
			p.capacity = 2;
			p.VertexC = {{-1., 1.}, {1., 1.}, {0., 2.}, {0., 3.}, {0., 0.}};
			p.d2root = {std::hypot(-1., 1.), std::hypot(1., 1.), 2., 3.};
			p.links = {{0, 1}, {2, 3}};
			p.linkLength = {2., 1.};
			return p;
		};
		Params radParams(prepareProblem(makeProb(Topology::Radial)), ap);
		Individual radIndiv(radParams, std::vector < std::vector < int > >{{0, 1}, {2, 3}});
		CHECK(radIndiv.computeBlockage(radParams) == std::vector < int >{1});

		// With an interior terminal 4 at (0, 4) in {2, 4, 3}, ringed still counts only the fed ends {2, 3} -> 2.
		Problem ring = makeProb(Topology::Ringed);
		ring.capacity = 3;
		ring.VertexC = {{-1., 1.}, {1., 1.}, {0., 2.}, {0., 3.}, {0., 4.}, {0., 0.}};
		ring.d2root = {std::hypot(-1., 1.), std::hypot(1., 1.), 2., 3., 4.};
		ring.links = {{0, 1}, {2, 4}, {4, 3}};
		ring.linkLength = {2., 2., 1.};
		Params ringParams(prepareProblem(ring), ap);
		Individual ringIndiv(ringParams, std::vector < std::vector < int > >{{0, 1}, {2, 4, 3}});
		CHECK(ringIndiv.computeBlockage(ringParams) == std::vector < int >{2});
	});

	if (nFailures > 0)
	{
		std::cout << nFailures << " test(s) failed" << std::endl;
		return 1;
	}
	std::cout << "All tests passed" << std::endl;
	return 0;
}
