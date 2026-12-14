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

struct PyResult : SolveResult {
    std::string log;
    const SolutionEntry& pool_member(size_t i) const {
        if (i >= pool.size()) throw nb::index_error();
        return pool[i];
    }
};

static_assert(sizeof(int) == sizeof(int32_t) && alignof(int) == alignof(int32_t));
static_assert(sizeof(std::array<int, 2>) == 2 * sizeof(int32_t));
static_assert(sizeof(std::array<int, 3>) == 3 * sizeof(int32_t));

using DoubleArray = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using IntArray = nb::ndarray<const int32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using CoordArray = nb::ndarray<const double, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>;
using LinkArray = nb::ndarray<const int32_t, nb::shape<-1, 2>, nb::c_contig, nb::device::cpu>;
using TripleArray = nb::ndarray<const int32_t, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>;

template <class Fn>
static void forEachAlgoParam(AlgorithmParameters& ap, Fn&& fn) {
    fn("mu", ap.mu);
    fn("lambda_", ap.lambda);
    fn("nb_elite", ap.nbElite);
    fn("nb_close", ap.nbClose);
    fn("nb_iter_penalty_management", ap.nbIterPenaltyManagement);
    fn("target_feasible", ap.targetFeasible);
    fn("penalty_decrease", ap.penaltyDecrease);
    fn("penalty_increase", ap.penaltyIncrease);
    fn("seed", ap.seed);
    fn("nb_iter_no_improvement", ap.nbIterNoImprovement);
    fn("min_rel_improvement", ap.minRelImprovement);
    fn("max_restarts", ap.maxRestarts);
    fn("max_iter", ap.maxIter);
    fn("nb_iter_traces", ap.nbIterTraces);
    fn("time_limit", ap.timeLimit);
    fn("use_swap_star", ap.useSwapStar, true);
    fn("num_threads", ap.numThreads);
    fn("pool_size", ap.poolSize);
    fn("pool_max_dominators", ap.poolMaxDominators);
    fn("autotune", ap.autotune, true);
}

static nb::dict algoParamsToDict(AlgorithmParameters ap) {
    nb::dict d;
    forEachAlgoParam(ap, [&](const char* name, auto& field, bool asBool = false) {
        if (asBool) d[name] = static_cast<bool>(field);
        else d[name] = field;
    });
    return d;
}

static AlgorithmParameters algoParamsFromDict(const nb::dict& overrides) {
    AlgorithmParameters ap = default_algorithm_parameters();
    forEachAlgoParam(ap, [&](const char* name, auto& field, bool asBool = false) {
        if (!overrides.contains(name)) return;
        nb::object val = overrides[name];
        if (asBool) field = static_cast<int>(nb::cast<bool>(val));
        else field = nb::cast<std::decay_t<decltype(field)>>(val);
    });
    return ap;
}

NB_MODULE(_core, m) {
    // A ValueError, like the other invalid arguments, that callers can single out to retry without the initial solutions
    nb::exception<InitialSolutionError>(m, "InitialSolutionError", PyExc_ValueError);

    // decode() unpacks linkBits once and returns (groups, group_roots, ring_splits).
    nb::class_<SolutionEntry>(m, "_Entry")
        .def_ro("length", &SolutionEntry::length)
        .def_ro("blockage", &SolutionEntry::blockage)
        .def_prop_ro("linkbits", [](const SolutionEntry& self) -> nb::object {
            if (self.linkBits.empty()) return nb::none();
            return nb::bytes(reinterpret_cast<const char*>(self.linkBits.data()), self.linkBits.size());
        })
        .def("decode", [](const SolutionEntry& self) {
            DecodedSolution decoded = self.decode();
            nb::list roots;
            const bool ringed = self.problemData && self.problemData->topology == Topology::Ringed;
            for (const RootPair& pair : decoded.groupRoots) {
                if (ringed) roots.append(nb::make_tuple(pair.first, pair.last));
                else roots.append(pair.first);
            }
            return nb::make_tuple(std::move(decoded.groups), std::move(roots), std::move(decoded.ringSplits));
        });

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
        .def_ro("tuning", &PyResult::tuning)
        .def_ro("termination", &PyResult::termination)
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
        return algoParamsToDict(default_algorithm_parameters());
    });

    m.def("link_blockmap", [](CoordArray VertexC, int nb_roots, LinkArray links,
                              IntArray blockage_targets, CoordArray blockage_coords) {
        const size_t E = links.shape(0);

        BlockmapInput input;
        input.nbTerminals = static_cast<int>(static_cast<int64_t>(VertexC.shape(0)) - nb_roots);
        input.nbRoots = nb_roots;
        input.vertexC = VertexC.data();
        input.nbVertices = VertexC.shape(0);
        input.links = reinterpret_cast<const std::array<int, 2>*>(links.data());
        input.nbLinks = E;
        input.blockageTargets = blockage_targets.data();
        input.nbBlockageTargets = blockage_targets.shape(0);
        input.blockageCoords = blockage_coords.data();
        input.nbBlockageCoords = blockage_coords.shape(0);

        auto out = std::make_unique<std::vector<uint8_t>>();
        int rowBytes = 0;
        {
            nb::gil_scoped_release release;
            rowBytes = computeLinkBlockmapBytes(input, *out);
        }
        uint8_t* dataPtr = out->data();
        nb::capsule owner(out.release(), [](void * p) noexcept {
            delete static_cast<std::vector<uint8_t> *>(p);
        });
        size_t shape[3] = {E, size_t(nb_roots), size_t(rowBytes)};
        return nb::ndarray<nb::numpy, uint8_t, nb::shape<-1, -1, -1>>(
            dataPtr, 3, shape, owner);
    },
    nb::arg("VertexC"), nb::arg("nb_roots"), nb::arg("links"),
    nb::arg("blockage_targets"), nb::arg("blockage_coords"));

    // The problem is prepared and solved in one call: preparing it takes a fraction of a millisecond,
    // so keeping a prepared problem across solves would save nothing.
    m.def("solve", [](CoordArray VertexC, DoubleArray d2root, int nb_roots, LinkArray links, DoubleArray link_length,
                      IntArray blockage_targets, CoordArray blockage_coords,
                      LinkArray crossing_pairs, TripleArray crossing_triples, IntArray inflow,
                      bool ringed, int capacity, bool balanced, int feeders_lb, int feeders_ub,
                      IntArray root_feeders_lb, IntArray root_feeders_ub, IntArray root_capacity,
                      nb::dict algorithm_parameters,
                      bool verbose, nb::handle log_callback,
                      std::vector<nb::bytes> initial_linkbits) {
        ProblemView problem;
        problem.topology = ringed ? Topology::Ringed : Topology::Radial;
        problem.nbRoots = nb_roots;
        problem.vertexC = VertexC.data();
        problem.nbVertices = VertexC.shape(0);
        problem.d2root = d2root.data();
        problem.nbD2root = d2root.shape(0);
        problem.links = reinterpret_cast<const std::array<int, 2>*>(links.data());
        problem.nbLinks = links.shape(0);
        problem.linkLength = link_length.data();
        problem.nbLinkLength = link_length.shape(0);
        problem.blockageTargets = blockage_targets.data();
        problem.nbBlockageTargets = blockage_targets.shape(0);
        problem.blockageCoords = blockage_coords.data();
        problem.nbBlockageCoords = blockage_coords.shape(0);
        problem.crossingPairs = reinterpret_cast<const std::array<int, 2>*>(crossing_pairs.data());
        problem.nbCrossingPairs = crossing_pairs.shape(0);
        problem.crossingTriples = reinterpret_cast<const std::array<int, 3>*>(crossing_triples.data());
        problem.nbCrossingTriples = crossing_triples.shape(0);
        problem.inflow = inflow.data();
        problem.nbInflow = inflow.shape(0);
        problem.capacity = capacity;
        problem.balanced = balanced;
        problem.feedersMin = feeders_lb;
        problem.feedersMax = feeders_ub;
        problem.rootFeedersMin = root_feeders_lb.data();
        problem.nbRootFeedersMin = root_feeders_lb.shape(0);
        problem.rootFeedersMax = root_feeders_ub.data();
        problem.nbRootFeedersMax = root_feeders_ub.shape(0);
        problem.rootCapacity = root_capacity.data();
        problem.nbRootCapacity = root_capacity.shape(0);

        const AlgorithmParameters ap = algoParamsFromDict(algorithm_parameters);

        std::vector<std::vector<uint8_t>> initial_link_bits;
        initial_link_bits.reserve(initial_linkbits.size());
        for (const nb::bytes& raw : initial_linkbits) {
            const auto* ptr = reinterpret_cast<const uint8_t*>(raw.c_str());
            initial_link_bits.emplace_back(ptr, ptr + raw.size());
        }

        CallbackStreamBuf buf(log_callback);
        std::ostream log_stream(&buf);

        PyResult result{};
        {
            nb::gil_scoped_release release;
            static_cast<SolveResult&>(result) =
                solveProblem(prepareProblem(problem), ap, initial_link_bits, verbose, log_stream);
        }
        result.log = buf.get_log();
        return result;
    },
    nb::arg("VertexC"), nb::arg("d2root"), nb::arg("nb_roots"), nb::arg("links"), nb::arg("link_length"),
    nb::arg("blockage_targets"), nb::arg("blockage_coords"),
    nb::arg("crossing_pairs"), nb::arg("crossing_triples"), nb::arg("inflow"),
    nb::arg("ringed"), nb::arg("capacity"), nb::arg("balanced"),
    nb::arg("feeders_lb"), nb::arg("feeders_ub"),
    nb::arg("root_feeders_lb"), nb::arg("root_feeders_ub"), nb::arg("root_capacity"),
    nb::arg("algorithm_parameters"),
    nb::arg("verbose"), nb::arg("log_callback").none(),
    nb::arg("initial_linkbits"));
}
