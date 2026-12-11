#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cstdint>
#include <streambuf>
#include <string>
#include <vector>

#include "AlgorithmParameters.h"
#include "Blockmap.h"
#include "Solve.h"

namespace nb = nanobind;

// Custom streambuf that captures log output and optionally invokes a Python callback per line.
class CallbackStreamBuf : public std::streambuf {
    std::string line_buf_;
    std::string full_log_;
    nb::object callback_;
    bool has_callback_;
protected:
    int overflow(int c) override {
        if (c != EOF) {
            line_buf_.push_back(static_cast<char>(c));
            if (c == '\n') flush_line();
        }
        return c;
    }
    int sync() override { flush_line(); return 0; }
private:
    void flush_line() {
        if (line_buf_.empty()) return;
        full_log_ += line_buf_;
        if (has_callback_) {
            nb::gil_scoped_acquire gil;
            callback_(nb::str(line_buf_.c_str(), line_buf_.size()));
        }
        line_buf_.clear();
    }
public:
    CallbackStreamBuf(nb::handle cb)
        : callback_(nb::borrow(cb)), has_callback_(!callback_.is_none()) {}
    const std::string& get_log() const { return full_log_; }
};

struct Prepared { std::shared_ptr<const ProblemData> data; };

struct PyResult : SolveResult {
    std::string log;
    const SolutionEntry& pool_member(size_t i) const {
        if (i >= pool.size()) throw nb::index_error();
        return pool[i];
    }
};

using DoubleArray = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using IntArray = nb::ndarray<const int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using CoordArray = nb::ndarray<const double, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>;
using LinkArray = nb::ndarray<const int64_t, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>;
using TripleArray = nb::ndarray<const int64_t, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>;

NB_MODULE(_core, m) {
    // groups, ring_splits and linkbits are properties: groups/ring_splits decode from linkBits on demand.
    nb::class_<SolutionEntry>(m, "_Entry")
        .def_ro("length", &SolutionEntry::length)
        .def_prop_ro("blockage", [](const SolutionEntry& self) {
            nb::list out;
            for (int v : self.blockage) out.append(v);
            return nb::tuple(out);
        })
        .def_prop_ro("linkbits", [](const SolutionEntry& self) -> nb::object {
            if (self.linkBits.empty()) return nb::none();
            return nb::bytes(reinterpret_cast<const char*>(self.linkBits.data()), self.linkBits.size());
        })
        .def_prop_ro("groups", [](const SolutionEntry& self) { return self.groups(); })
        // A root per radial subtree; for rings, the roots of the first and of the last terminal
        .def_prop_ro("group_roots", [](const SolutionEntry& self) {
            nb::list roots;
            const bool ringed = self.problemData && self.problemData->topology == Topology::Ringed;
            for (const RootPair& pair : self.groupRoots()) {
                if (ringed) roots.append(nb::make_tuple(pair.first, pair.last));
                else roots.append(pair.first);
            }
            return roots;
        })
        .def_prop_ro("ring_splits", [](const SolutionEntry& self) { return self.ringSplits(); });

    // Read-only: without the GIL, a write racing a read would be a data race on the members.
    nb::class_<PyResult>(m, "_Result")
        .def_ro("best", &PyResult::best, nb::rv_policy::reference_internal)
        .def_ro("feasible", &PyResult::feasible)
        .def_ro("load_violation", &PyResult::loadViolation)
        .def_ro("feeders_shortfall", &PyResult::feedersShortfall)
        .def_ro("root_feeders_violation", &PyResult::rootFeedersViolation)
        .def_ro("root_load_violation", &PyResult::rootLoadViolation)
        .def_ro("n_unavailable", &PyResult::unavailable)
        .def_ro("n_crossings", &PyResult::crossings)
        .def_ro("time", &PyResult::activeTime)
        .def_ro("termination", &PyResult::termination)
        .def_ro("tuning_level", &PyResult::tuning)
        .def_ro("discovery_time", &PyResult::discoveryTime)
        .def_ro("discovery_iter", &PyResult::discoveryIter)
        .def_ro("discovery_restart", &PyResult::discoveryRestart)
        .def_ro("n_restarts", &PyResult::nbRestarts)
        .def_ro("iterations", &PyResult::nbIterations)
        .def_ro("log", &PyResult::log)
        .def_prop_ro("n_pool", [](const PyResult& self) { return self.pool.size(); })
        // reference_internal wraps the member in place and keeps the parent alive
        .def("pool_member", &PyResult::pool_member, nb::arg("index"), nb::rv_policy::reference_internal);

    m.def("default_algorithm_parameters", []() {
        AlgorithmParameters ap = default_algorithm_parameters();
        nb::dict d;
        d["mu"] = ap.mu;
        d["lambda_"] = ap.lambda;
        d["nb_elite"] = ap.nbElite;
        d["nb_close"] = ap.nbClose;
        d["nb_iter_penalty_management"] = ap.nbIterPenaltyManagement;
        d["target_feasible"] = ap.targetFeasible;
        d["penalty_decrease"] = ap.penaltyDecrease;
        d["penalty_increase"] = ap.penaltyIncrease;
        d["seed"] = ap.seed;
        d["nb_iter_no_improvement"] = ap.nbIterNoImprovement;
        d["min_rel_improvement"] = ap.minRelImprovement;
        d["max_restarts"] = ap.maxRestarts;
        d["max_iter"] = ap.maxIter;
        d["nb_iter_traces"] = ap.nbIterTraces;
        d["time_limit"] = ap.timeLimit;
        d["use_swap_star"] = (bool)ap.useSwapStar;
        d["num_threads"] = ap.numThreads;
        d["pool_size"] = ap.poolSize;
        d["pool_max_dominators"] = ap.poolMaxDominators;
        d["autotune"] = (bool)ap.autotune;
        return d;
    });

    m.def("link_blockmap", [](CoordArray VertexC, int nb_roots, LinkArray links,
                              IntArray blockage_targets, CoordArray blockage_coords) {
        auto checked = [](int64_t value) {
            if (value < INT_MIN || value > INT_MAX) throw std::invalid_argument("Index exceeds int range.");
            return static_cast<int>(value);
        };
        const size_t E = links.shape(0);
        std::vector<std::array<int, 2>> linkVec(E);
        for (size_t e = 0; e < E; ++e) linkVec[e] = {checked(links(e, 0)), checked(links(e, 1))};
        std::vector<int> targetsVec(blockage_targets.shape(0));
        for (size_t i = 0; i < blockage_targets.shape(0); ++i) targetsVec[i] = checked(blockage_targets(i));

        BlockmapInput input;
        input.nbTerminals = static_cast<int>(static_cast<int64_t>(VertexC.shape(0)) - nb_roots);
        input.nbRoots = nb_roots;
        input.vertexC = VertexC.data();
        input.nbVertices = VertexC.shape(0);
        input.links = linkVec.empty() ? nullptr : linkVec.data();
        input.nbLinks = E;
        input.blockageTargets = targetsVec.empty() ? nullptr : targetsVec.data();
        input.nbBlockageTargets = targetsVec.size();
        input.blockageCoords = blockage_coords.shape(0) == 0 ? nullptr : blockage_coords.data();
        input.nbBlockageCoords = blockage_coords.shape(0);

        auto * out = new std::vector<uint8_t>();
        int rowBytes = 0;
        try {
            nb::gil_scoped_release release;
            rowBytes = computeLinkBlockmapBytes(input, *out);
        } catch (...) {
            delete out;
            throw;
        }
        nb::capsule owner(out, [](void * p) noexcept {
            delete static_cast<std::vector<uint8_t> *>(p);
        });
        size_t shape[3] = {E, size_t(nb_roots), size_t(rowBytes)};
        return nb::ndarray<nb::numpy, uint8_t, nb::shape<-1, -1, -1>>(
            out->data(), 3, shape, owner);
    },
    nb::arg("VertexC"), nb::arg("nb_roots"), nb::arg("links"),
    nb::arg("blockage_targets"), nb::arg("blockage_coords"));

    nb::class_<Prepared>(m, "PreparedProblem")
        .def_prop_ro("n_link_bits", [](const Prepared& p) { return p.data->nbLinkBits; })
        .def_prop_ro("nb_roots", [](const Prepared& p) { return p.data->nbRoots; });
    m.def("prepare", [](CoordArray VertexC, DoubleArray d2root, int nb_roots, LinkArray links, DoubleArray link_length,
                      IntArray blockage_targets, CoordArray blockage_coords, LinkArray crossing_pairs, TripleArray crossing_triples, IntArray inflow,
                      bool ringed, int capacity, bool balanced, int feeders_lb, int feeders_ub,
                      IntArray root_feeders_lb, IntArray root_feeders_ub, IntArray root_capacity) {
        auto checked = [](int64_t value) {
            if (value < INT_MIN || value > INT_MAX) throw std::invalid_argument("Index or inflow exceeds int range.");
            return static_cast<int>(value);
        };
        Problem problem;
        problem.topology = ringed ? Topology::Ringed : Topology::Radial;
        problem.nbRoots = nb_roots;
        problem.VertexC.resize(VertexC.shape(0));
        for (size_t i = 0; i < VertexC.shape(0); i++) problem.VertexC[i] = {VertexC(i, 0), VertexC(i, 1)};
        problem.d2root.assign(d2root.data(), d2root.data() + d2root.shape(0));
        problem.links.resize(links.shape(0));
        for (size_t e = 0; e < links.shape(0); e++) problem.links[e] = {checked(links(e, 0)), checked(links(e, 1))};
        problem.linkLength.assign(link_length.data(), link_length.data() + link_length.shape(0));
        for (size_t i = 0; i < blockage_targets.shape(0); ++i) problem.blockageTargets.push_back(checked(blockage_targets(i)));
        problem.blockageCoords.resize(blockage_coords.shape(0));
        for (size_t i = 0; i < blockage_coords.shape(0); ++i) problem.blockageCoords[i] = {blockage_coords(i, 0), blockage_coords(i, 1)};
        for (size_t i = 0; i < crossing_pairs.shape(0); ++i)
            problem.crossingPairs.push_back({checked(crossing_pairs(i, 0)), checked(crossing_pairs(i, 1))});
        for (size_t i = 0; i < crossing_triples.shape(0); ++i)
            problem.crossingTriples.push_back(
                {checked(crossing_triples(i, 0)), checked(crossing_triples(i, 1)), checked(crossing_triples(i, 2))});
        for (size_t i = 0; i < inflow.shape(0); ++i) problem.inflow.push_back(checked(inflow(i)));
        problem.capacity = capacity;
        problem.balanced = balanced;
        problem.feedersMin = feeders_lb;
        problem.feedersMax = feeders_ub;
        for (size_t i = 0; i < root_feeders_lb.shape(0); ++i) problem.rootFeedersMin.push_back(checked(root_feeders_lb(i)));
        for (size_t i = 0; i < root_feeders_ub.shape(0); ++i) problem.rootFeedersMax.push_back(checked(root_feeders_ub(i)));
        for (size_t i = 0; i < root_capacity.shape(0); ++i) problem.rootCapacity.push_back(checked(root_capacity(i)));

        nb::gil_scoped_release release;
        return Prepared{prepareProblem(problem)};
    },
    nb::arg("VertexC"), nb::arg("d2root"), nb::arg("nb_roots"), nb::arg("links"), nb::arg("link_length"),
    nb::arg("blockage_targets"), nb::arg("blockage_coords"), nb::arg("crossing_pairs"), nb::arg("crossing_triples"), nb::arg("inflow"),
    nb::arg("ringed"), nb::arg("capacity"), nb::arg("balanced"),
    nb::arg("feeders_lb"), nb::arg("feeders_ub"),
    nb::arg("root_feeders_lb"), nb::arg("root_feeders_ub"), nb::arg("root_capacity"));

    m.def("solve", [](const Prepared& prepared,
                      int mu, int lambda_, int nb_elite, int nb_close,
                      int nb_iter_penalty_management, double target_feasible, double penalty_decrease,
                      double penalty_increase, int seed, int nb_iter_no_improvement, double min_rel_improvement,
                      int max_restarts, int max_iter, int nb_iter_traces, double time_limit,
                      bool use_swap_star, int num_threads, int pool_size, int pool_max_dominators, bool autotune,
                      bool verbose, nb::handle log_callback,
                      std::vector<std::vector<std::vector<int>>> initial_solutions,
                      std::vector<nb::bytes> initial_linkbits,
                      bool allow_infeasible_initial) {
        AlgorithmParameters ap{};
        ap.mu = mu;
        ap.lambda = lambda_;
        ap.nbElite = nb_elite;
        ap.nbClose = nb_close;
        ap.nbIterPenaltyManagement = nb_iter_penalty_management;
        ap.targetFeasible = target_feasible;
        ap.penaltyDecrease = penalty_decrease;
        ap.penaltyIncrease = penalty_increase;
        ap.seed = seed;
        ap.nbIterNoImprovement = nb_iter_no_improvement;
        ap.minRelImprovement = min_rel_improvement;
        ap.maxRestarts = max_restarts;
        ap.maxIter = max_iter;
        ap.nbIterTraces = nb_iter_traces;
        ap.timeLimit = time_limit;
        ap.useSwapStar = use_swap_star;
        ap.numThreads = num_threads;
        ap.poolSize = pool_size;
        ap.poolMaxDominators = pool_max_dominators;
        ap.autotune = autotune;

        std::vector<std::vector<uint8_t>> seed_link_bits;
        seed_link_bits.reserve(initial_linkbits.size());
        for (const nb::bytes& raw : initial_linkbits) {
            const auto* ptr = reinterpret_cast<const uint8_t*>(raw.c_str());
            seed_link_bits.emplace_back(ptr, ptr + raw.size());
        }

        CallbackStreamBuf buf(log_callback);
        std::ostream log_stream(&buf);

        PyResult result{};
        {
            nb::gil_scoped_release release;
            static_cast<SolveResult&>(result) = solveProblem(prepared.data, ap, initial_solutions,
                seed_link_bits, allow_infeasible_initial, verbose, log_stream);
        }
        result.log = buf.get_log();
        return result;
    },
    nb::arg("problem"),
    nb::arg("mu"), nb::arg("lambda_"), nb::arg("nb_elite"), nb::arg("nb_close"),
    nb::arg("nb_iter_penalty_management"), nb::arg("target_feasible"),
    nb::arg("penalty_decrease"), nb::arg("penalty_increase"), nb::arg("seed"),
    nb::arg("nb_iter_no_improvement"), nb::arg("min_rel_improvement"),
    nb::arg("max_restarts"), nb::arg("max_iter"), nb::arg("nb_iter_traces"), nb::arg("time_limit"),
    nb::arg("use_swap_star"), nb::arg("num_threads"), nb::arg("pool_size"), nb::arg("pool_max_dominators"), nb::arg("autotune"),
    nb::arg("verbose"), nb::arg("log_callback").none() = nb::none(),
    nb::arg("initial_solutions") = std::vector<std::vector<std::vector<int>>>(),
    nb::arg("initial_linkbits") = std::vector<nb::bytes>(),
    nb::arg("allow_infeasible_initial") = false);
}
