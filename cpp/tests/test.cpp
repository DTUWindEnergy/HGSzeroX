//
// Functional tests of the C++ interface (Problem, Params, Genetic, Population) on grid problems: the
// terminals of a grid are linked to their horizontal, vertical and diagonal neighbors, and the two
// diagonals of each cell cross. Built with HGS_CHECK_MOVES, the local search also verifies the pricing
// of every move it applies.
//

#include "AlgorithmParameters.h"
#include "Genetic.h"
#include "Solve.h"
#include <cmath>
#include <iostream>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// Unlike assert, also active in release builds
#define CHECK(condition) do { if (!(condition)) throw std::runtime_error(std::string("CHECK failed at line ") + std::to_string(__LINE__) + ": " #condition); } while (0)

static int nbFailures = 0;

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
		nbFailures++;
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
		result.pool.push_back({member.length, member.blockage});
		result.poolGroups.push_back(decodeGroupsFromLinkBits(params.d(), member.linkBits));
	}
	return result;
}

// Checks a solution against the problem from scratch, independently of the solver's evaluation
static double checkSolution(const Problem & problem, const std::vector < std::vector < int > > & groups)
{
	const int T = (int)problem.d2root.size();
	std::map < std::pair < int, int >, int > linkOf;
	for (int e = 0; e < (int)problem.links.size(); e++)
	{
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
				CHECK(it != linkOf.end()); // only available links
				used.insert(it->second);
				length += problem.linkLength[it->second];
			}
		}
		CHECK(std::isfinite(problem.d2root[group.front()]));
		length += problem.d2root[group.front()];
		if (problem.topology == Topology::Ringed)
		{
			CHECK(std::isfinite(problem.d2root[group.back()]));
			length += problem.d2root[group.back()];
		}
		else if (problem.topology == Topology::Radial && group.size() > 1)
			CHECK(!std::isfinite(problem.d2root[group.back()]) || problem.d2root[group.front()] <= problem.d2root[group.back()]); // fed at the cheaper end
		const int groupCap = problem.topology == Topology::Ringed ? 2 * problem.capacity : problem.capacity;
		CHECK(load <= groupCap);
	}
	for (int t = 0; t < T; t++) CHECK(seen[t] == 1);
	const int feeders = (problem.topology == Topology::Ringed ? 2 : 1) * (int)groups.size();
	CHECK(feeders >= problem.feedersMin);
	CHECK(problem.feedersMax < 0 || feeders <= problem.feedersMax);
	for (const auto & pair : problem.crossingPairs)
		CHECK(!(used.count(pair[0]) && used.count(pair[1]))); // no crossings
	for (const auto & triple : problem.crossingTriples)
	{
		int nb = 0;
		for (int e : triple) if (e >= 0 && used.count(e)) nb++;
		CHECK(nb <= 1);
	}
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
		int nbDominating = 0;
		const double eps = 1.e-8 * std::max(1., result.eval.length);
		for (size_t j = 0; j < result.pool.size(); j++)
		{
			if (i == j || result.pool[j].first > result.pool[i].first + eps) continue;
			bool blkDom = true;
			for (size_t r = 0; r < result.pool[i].second.size(); r++)
				if (result.pool[j].second[r] > result.pool[i].second[r]) { blkDom = false; break; }
			if (blkDom) nbDominating++;
		}
		CHECK(nbDominating <= poolMaxDominators);
	}
}

int main()
{
	AlgorithmParameters ap = default_algorithm_parameters();
	ap.nbIterNoImprovement = 2000;
	ap.maxRestarts = 0;
	ap.seed = 1;

	run("radial subtrees use only available links and do not cross", [&] {
		Problem problem = grid(6, 7, -1.5, 2.5, Topology::Radial, 5, 0.2);
		Result result = solve(problem, ap);
		const double length = checkSolution(problem, result.groups);
		CHECK(std::fabs(length - result.eval.length) < 1.e-6);
		CHECK(result.eval.isFeasible);
		checkPool(result, ap.poolSize, ap.poolMaxDominators);
		for (const auto & groups : result.poolGroups) checkSolution(problem, groups);
	});

	run("a pool with max dominators 0 keeps only the Pareto front", [&] {
		Problem problem = grid(6, 7, -1.5, 2.5, Topology::Radial, 5, 0.2);
		AlgorithmParameters ap2 = ap;
		ap2.poolMaxDominators = 0;
		Result result = solve(problem, ap2);
		checkPool(result, ap2.poolSize, 0);
		for (const auto & groups : result.poolGroups) checkSolution(problem, groups);
	});

	run("rings use only available links and do not cross", [&] {
		Problem problem = grid(5, 6, 2.5, -1.5, Topology::Ringed, 4, 0.1);
		Result result = solve(problem, ap);
		const double length = checkSolution(problem, result.groups);
		CHECK(std::fabs(length - result.eval.length) < 1.e-6);
		checkPool(result, ap.poolSize, ap.poolMaxDominators);
	});

	run("a ring of a single terminal pays two feeders", [&] {
		Problem problem = grid(1, 3, 1., -10., Topology::Ringed, 1);
		problem.feedersMin = 6;
		Result result = solve(problem, ap);
		CHECK(result.groups.size() == 3);
		CHECK(std::fabs(result.eval.length - 2. * (problem.d2root[0] + problem.d2root[1] + problem.d2root[2])) < 1.e-6);
	});

	run("balanced loads with an exact group count", [&] {
		Problem problem = grid(5, 5, 2., -2., Topology::Radial, 6, 0.3, 7);
		problem.feedersMin = problem.feedersMax = 5;
		problem.balanced = true;
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		CHECK(result.groups.size() == 5);
		for (const auto & g : result.groups) CHECK(g.size() == 5);
	});

	run("group count above the minimum", [&] {
		Problem problem = grid(4, 6, -1., 1.5, Topology::Radial, 8);
		problem.feedersMin = 6;
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		CHECK(result.groups.size() >= 6);
	});

	run("ring feeder bounds round odd values to even counts", [&] {
		Problem problem = grid(2, 4, 1., -1., Topology::Ringed, 4);
		problem.feedersMin = 3;
		problem.feedersMax = 5;
		auto result = solveProblem(prepareProblem(problem), ap);
		CHECK(result.feasible && result.feedersShortfall == 0);
		CHECK(result.best.groups().size() == 2);
		problem.feedersMax = 3;
		bool thrown = false;
		try { prepareProblem(problem); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown);
	});

	run("unequal inflow", [&] {
		Problem problem = grid(4, 5, 2., -1., Topology::Radial, 7);
		for (int t = 0; t < 20; t++) problem.inflow.push_back(1 + t % 3);
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
	});

	run("terminals without a feeder are inside their subtrees", [&] {
		Problem problem = grid(4, 4, -1., 1.5, Topology::Radial, 6);
		for (int t : {0, 4, 8, 12}) problem.d2root[t] = INFINITY; // the column next to the root
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
	});

	run("an isolated terminal gets its own subtree", [&] {
		Problem problem = grid(3, 3, 1., -2., Topology::Radial, 9);
		problem.VertexC.insert(problem.VertexC.end() - 1, {10., 10.});
		problem.d2root.push_back(std::hypot(9., 12.));
		Result result = solve(problem, ap);
		checkSolution(problem, result.groups);
		bool isAlone = false;
		for (const auto & group : result.groups) isAlone |= (group.size() == 1 && group[0] == 9);
		CHECK(isAlone);
	});

	run("larger sparse grid with crossings", [&] {
		Problem problem = grid(10, 12, 5.5, -2., Topology::Radial, 9, 0.15, 3);
		AlgorithmParameters ap2 = ap;
		ap2.nbIterNoImprovement = 1000;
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
		try { Individual(params, {{0, 2, 1}, {3, 4, 5}}); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown); // 0-2 is not a link
		thrown = false;
		try { Individual(params, {{0, 4}, {1, 3}, {2, 5}}); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown); // the diagonals 0-4 and 1-3 cross
		Individual infeasible(params, {{0, 4}, {1, 3}, {2, 5}}, true);
		CHECK(infeasible.eval.nbCrossings == 1 && !infeasible.eval.isFeasible);
		Result result = solve(problem, ap, {{{0, 1, 2}, {3, 4, 5}}});
		checkSolution(problem, result.groups);
	});

	run("malformed problems are rejected", [&] {
		auto rejects = [&](Problem problem) {
			try { Params params(problem, ap, false); } catch (const std::invalid_argument &) { return true; }
			return false;
		};
		Problem base = grid(2, 2, 0.5, -1., Topology::Radial, 2);
		Problem p = base; p.links.push_back({0, 0}); p.linkLength.push_back(1.); CHECK(rejects(p));
		p = base; p.links.push_back({0, 1}); p.linkLength.push_back(1.); CHECK(rejects(p)); // repeated link
		p = base; p.crossingPairs.push_back({0, 99}); CHECK(rejects(p));
		p = base; p.feedersMax = 1; CHECK(rejects(p)); // 4 terminals in one group of 2
		p = base; p.VertexC.pop_back(); CHECK(rejects(p));
		p = base; p.inflow = {1, 1, 3, 1}; CHECK(rejects(p)); // inflow above the group load
	});

	run("threaded search produces valid crossing-free solutions", [&] {
		Problem problem = grid(6, 6, 2.5, -1., Topology::Radial, 6, 0.2);
		for (int threads : {2, 4})
		{
			AlgorithmParameters ap2 = ap;
			ap2.nbIterNoImprovement = 500;
			ap2.numThreads = threads;
			Result r = solve(problem, ap2);
			CHECK(r.eval.isFeasible);
			checkSolution(problem, r.groups);
		}
	});

	run("a prepared problem owns immutable data across searches", [&] {
		Problem problem = grid(1, 7, 0., -1., Topology::Radial, 7);
		problem.links.clear();
		problem.linkLength.clear();
		problem.crossingPairs.clear();
		auto prepared = prepareProblem(problem);
		problem.d2root.assign(7, INFINITY);
		for (int threads : {1, 2})
		{
			AlgorithmParameters options = ap;
			options.numThreads = threads;
			options.nbIterNoImprovement = 5;
			const auto result = solveProblem(prepared, options);
			CHECK(result.feasible && result.best.groups().size() == 7);
			CHECK(result.discoveryTime <= result.activeTime);
			CHECK(result.termination == "no_improvement");
		}
	});

	run("weighted ring open point determines feasibility", [&] {
		Problem problem = grid(1, 3, 0., -1., Topology::Ringed, 3);
		problem.feedersMax = 2;
		problem.inflow = {2, 2, 2};
		Params params(problem, ap);
		Individual overloaded(params, {{0, 1, 2}}, true);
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
			Problem problem = grid(3, 4, 1.5, -1., topo, topo == Topology::Ringed ? 3 : 6, 0.1);
			auto prepared = prepareProblem(problem);
			AlgorithmParameters options = ap;
			options.nbIterNoImprovement = 400;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(result.nbRestarts == 0 && result.discoveryRestart == 0);
			CHECK(result.discoveryIter >= 0 && result.discoveryIter <= result.nbIterations);
			CHECK(!result.best.linkBits.empty());
			CHECK(result.best.nbLinkBits == prepared->nbLinkBits);
			const auto decoded = result.best.groups();
			CHECK(result.best.ringSplits().size() == (topo == Topology::Ringed ? decoded.size() : 0));
			const double len = checkSolution(problem, decoded);
			CHECK(std::fabs(len - result.best.length) < 1.e-6);

			// Warm-start from packed linkbits
			auto seeded = solveProblem(prepared, options, {}, {result.best.linkBits});
			CHECK(seeded.feasible);
			CHECK(seeded.best.length <= result.best.length + 1.e-6);

			// Reject malformed linkbits (wrong byte count / non-zero padding)
			bool thrown = false;
			try { solveProblem(prepared, options, {}, {{0xFF}}); }
			catch (const std::invalid_argument &) { thrown = true; }
			CHECK(thrown);
		}
	});

	run("crossing triples count pairwise crossings and validate structure", [&] {
		Problem problem = grid(1, 6, 2.5, -2., Topology::Radial, 6);
		problem.links = {{0, 1}, {2, 3}, {4, 5}, {1, 2}, {3, 4}};
		problem.linkLength = {1., 1., 1., 1., 1.};
		problem.crossingPairs = {{0, 3}};
		problem.crossingTriples = {{0, 1, 2}, {2, 4, -1}};
		auto prepared = prepareProblem(problem);
		Params params(prepared, ap);
		// Using links 0, 1, 2 (a full triple: 3 crossings) plus 3 (pair with 0: +1) and 4 (triple with 2: +1) = 5 crossings
		Individual indiv(params, {{0, 1, 2, 3, 4, 5}}, true);
		CHECK(indiv.eval.nbCrossings == 5);
		// Reject link in two pairs, three triples, or crossing twice
		auto rejects = [&](Problem p) {
			try { prepareProblem(p); } catch (const std::invalid_argument &) { return true; }
			return false;
		};
		Problem bad = problem; bad.crossingPairs.push_back({0, 4}); CHECK(rejects(bad));
		bad = problem; bad.crossingTriples.push_back({2, 3, -1}); CHECK(rejects(bad));
		bad = problem; bad.crossingTriples.push_back({0, 3, -1}); CHECK(rejects(bad));
		bad = problem; bad.crossingTriples.push_back({4, -1, -1}); CHECK(rejects(bad));
	});

	run("scale-free tolerances produce identical relative lengths across coordinate scales", [&] {
		Problem base = grid(5, 5, 2.0, -1.0, Topology::Radial, 5, 0.2);
		AlgorithmParameters scAp = ap;
		scAp.nbIterNoImprovement = 400;
		scAp.seed = 7;
		Result ref = solve(base, scAp);
		CHECK(ref.eval.isFeasible);
		for (double scale : {1.e-4, 1.e6})
		{
			Problem scaled = base;
			for (auto & pt : scaled.VertexC) { pt[0] *= scale; pt[1] *= scale; }
			for (double & d : scaled.d2root) d *= scale;
			for (double & l : scaled.linkLength) l *= scale;
			Result res = solve(scaled, scAp);
			CHECK(res.eval.isFeasible);
			CHECK(std::fabs(res.eval.length / scale - ref.eval.length) < 1.e-6 * ref.eval.length);
		}
	});

	run("multi-root radial and ringed routing with LinkBits round-trip", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = grid(4, 6, -1.5, 1.5, topo, 4, 0.2);
			// Replace single root with two roots on opposite sides of the 4x6 grid
			const int T = 4 * 6;
			problem.nbRoots = 2;
			problem.VertexC.resize(T + 2);
			problem.VertexC[T] = {-1.5, 1.5};
			problem.VertexC[T + 1] = {6.5, 1.5};
			problem.d2root.resize(size_t(T) * 2);
			for (int t = 0; t < T; ++t)
			{
				for (int r = 0; r < 2; ++r)
					problem.d2root[size_t(t) * 2 + size_t(r)] = std::hypot(
						problem.VertexC[t][0] - problem.VertexC[T + r][0],
						problem.VertexC[t][1] - problem.VertexC[T + r][1]);
			}
			auto prepared = prepareProblem(problem);
			CHECK(prepared->nbRoots == 2);
			CHECK(prepared->nbLinkBits == (int)problem.links.size() + T * 2);
			AlgorithmParameters options = ap;
			options.nbIterNoImprovement = 400;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(result.nbRestarts == 0 && result.discoveryRestart == 0);
			CHECK(result.discoveryIter >= 0 && result.discoveryIter <= result.nbIterations);
			CHECK(!result.best.linkBits.empty());
			const auto groups = result.best.groups();
			const auto roots = result.best.groupRoots();
			CHECK(groups.size() == roots.size());
			bool saw0 = false, saw1 = false;
			for (const RootPair & rp : roots)
			{
				CHECK((rp.first == 0 || rp.first == 1) && (rp.last == 0 || rp.last == 1));
				if (rp.first == 0 || rp.last == 0) saw0 = true;
				if (rp.first == 1 || rp.last == 1) saw1 = true;
			}
			CHECK(saw0 && saw1);

			// Warm-start round-trip via multi-root LinkBits and multi-threaded determinism
			auto seeded = solveProblem(prepared, options, {}, {result.best.linkBits});
			CHECK(seeded.feasible);
			CHECK(seeded.best.length <= result.best.length + 1.e-6);

			AlgorithmParameters par2 = options; par2.numThreads = 2;
			AlgorithmParameters par4 = options; par4.numThreads = 4;
			auto r2 = solveProblem(prepared, par2);
			auto r4 = solveProblem(prepared, par4);
			CHECK(r2.feasible && r4.feasible);
			CHECK(r2.crossings == 0 && r4.crossings == 0);
		}
	});

	run("multi-root per-root feeder count and substation capacity bounds", [&] {
		for (Topology topo : {Topology::Radial, Topology::Ringed})
		{
			Problem problem = grid(4, 6, -1.5, 1.5, topo, 4, 0.2);
			const int T = 4 * 6;
			problem.nbRoots = 2;
			problem.VertexC.resize(T + 2);
			problem.VertexC[T] = {-1.5, 1.5};
			problem.VertexC[T + 1] = {6.5, 1.5};
			problem.d2root.resize(size_t(T) * 2);
			for (int t = 0; t < T; ++t)
				for (int r = 0; r < 2; ++r)
					problem.d2root[size_t(t) * 2 + size_t(r)] = std::hypot(
						problem.VertexC[t][0] - problem.VertexC[T + r][0],
						problem.VertexC[t][1] - problem.VertexC[T + r][1]);
			const int fpg = topo == Topology::Ringed ? 2 : 1;
			// Force asymmetric split: root 0 gets at most 2*fpg feeders and at most 8 terminals; root 1 gets at least 2*fpg feeders
			problem.rootFeedersMax = {2 * fpg, -1};
			problem.rootFeedersMin = {0, 2 * fpg};
			problem.rootCapacity = {8, 20};
			auto prepared = prepareProblem(problem);
			CHECK(prepared->hasRootBounds);
			AlgorithmParameters options = ap;
			options.nbIterNoImprovement = 600;
			auto result = solveProblem(prepared, options);
			CHECK(result.feasible);
			CHECK(result.rootFeedersViolation == 0);
			CHECK(result.rootLoadViolation == 0.);
			const auto groups = result.best.groups();
			const auto roots = result.best.groupRoots();
			RootLoads rl;
			rl.reset(2);
			for (size_t g = 0; g < groups.size(); ++g)
				rl.add(*prepared, roots[g], (double)groups[g].size(), 1);
			CHECK(rl.feederViolation(*prepared) == 0);
			CHECK(rl.overflow(*prepared) == 0.);
			CHECK(rl.feeders[0] <= 2 * fpg);
			CHECK(rl.feeders[1] >= 2 * fpg);
			const auto splits = result.best.ringSplits();
			CHECK(splits.size() == (topo == Topology::Ringed ? groups.size() : 0));
		}
	});

	run("ring_splits shifts open points along chains of two-root rings to meet root capacities", [&] {
		// Two rings of 4 terminals from root 0 to root 1, and from root 1 to root 2, each balanced at 2 and 2:
		// root 0 has room for 1, root 1 for 4, so the first ring moves a terminal to root 1, which passes one on to root 2
		Problem problem = grid(1, 8, -1., 0., Topology::Ringed, 3);
		problem.nbRoots = 3;
		problem.VertexC.resize(8 + 3);
		problem.VertexC[8] = {-1., 0.};
		problem.VertexC[9] = {3.5, 3.};
		problem.VertexC[10] = {8., 0.};
		problem.d2root.resize(8 * 3);
		for (int t = 0; t < 8; ++t)
			for (int r = 0; r < 3; ++r)
				problem.d2root[size_t(t) * 3 + size_t(r)] = std::hypot(
					problem.VertexC[t][0] - problem.VertexC[8 + r][0],
					problem.VertexC[t][1] - problem.VertexC[8 + r][1]);
		problem.rootCapacity = {1, 4, 10};
		const auto prepared = prepareProblem(problem);
		const std::vector < std::vector < int > > groups = {{0, 1, 2, 3}, {4, 5, 6, 7}};
		const std::vector < RootPair > roots = {{0, 1}, {1, 2}};
		CHECK(computeRingSplits(*prepared, groups, &roots) == std::vector < int >({1, 1}));
		// Root 1 with room for 3 only: the rings already leave it as few terminals as they can, with root 0 full
		problem.rootCapacity = {1, 3, 10};
		CHECK(computeRingSplits(*prepareProblem(problem), groups, &roots) == std::vector < int >({1, 1}));
	});

	run("max_iter and max_restarts control stopping and restarts", [&] {
		Problem problem = grid(5, 5, 2., -1., Topology::Radial, 5, 0.2);
		auto prepared = prepareProblem(problem);
		for (int threads : {1, 2})
		{
			AlgorithmParameters lim = default_algorithm_parameters();
			lim.seed = 1;
			lim.numThreads = threads;
			lim.nbIterNoImprovement = 50;
			lim.maxIter = 200;
			auto r = solveProblem(prepared, lim);
			CHECK(r.feasible);
			CHECK(r.termination == "iteration_limit");
			CHECK(r.nbIterations == 200);
			CHECK(r.discoveryRestart <= r.nbRestarts);
		}
		AlgorithmParameters fin = default_algorithm_parameters();
		fin.seed = 1;
		fin.nbIterNoImprovement = 40;
		fin.maxRestarts = 2;
		auto r2 = solveProblem(prepared, fin);
		CHECK(r2.feasible && r2.termination == "no_improvement" && r2.nbRestarts == 2);
		// Unbounded run (maxRestarts == -1, maxIter == 0, timeLimit == 0) is rejected
		AlgorithmParameters bad = default_algorithm_parameters();
		bool thrown = false;
		try { solveProblem(prepared, bad); } catch (const std::invalid_argument &) { thrown = true; }
		CHECK(thrown);
	});

	run("autotune sizes the population for the budget and time_limit bounds active solve time", [&] {
		Problem problem = grid(5, 5, 2., -1., Topology::Radial, 5, 0.2);
		auto prepared = prepareProblem(problem);
		auto tuning = [&](int maxIter, bool autotune) {
			AlgorithmParameters opts = default_algorithm_parameters();
			opts.seed = 1;
			opts.maxIter = maxIter;
			opts.autotune = autotune;
			return solveProblem(prepared, opts).tuning;
		};
		CHECK(tuning(300, true) == "short");
		CHECK(tuning(1500, true) == "medium");
		CHECK(tuning(3000, true) == "long");
		CHECK(tuning(300, false) == "off");
		for (int threads : {1, 2})
		{
			AlgorithmParameters opts = default_algorithm_parameters();
			opts.seed = 1;
			opts.numThreads = threads;
			opts.timeLimit = 0.2;
			auto r = solveProblem(prepared, opts);
			CHECK(r.feasible);
			CHECK(r.termination == "time_limit");
			CHECK(r.discoveryTime <= r.activeTime);
			CHECK(r.activeTime >= 0.15 && r.activeTime < 2.);
			CHECK(r.tuning != "off" && r.tuning != "pending");
		}
	});

	if (nbFailures > 0)
	{
		std::cout << nbFailures << " test(s) failed" << std::endl;
		return 1;
	}
	std::cout << "All tests passed" << std::endl;
	return 0;
}
