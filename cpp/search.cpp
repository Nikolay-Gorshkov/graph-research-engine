#include "search_run.hpp"
#include "search_affine.hpp"
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace gre::search {
int diameter(int n, const Edges& edges, const std::string& method) {
    Graph g(n,edges);
    if (method == "auto") return g.diameter();
    if (method == "bit") return g.parallel_bfs();
    if (method == "bfs") return g.bfs();
    throw std::invalid_argument("Метод диаметра должен быть auto, bit или bfs");
}

bool within(int n, const Edges& edges, int t) {
    return Graph(n,edges).within(t);
}
template<class T> T get(const py::dict& options, const char* key, T fallback) {
    return options.contains(key) ? options[key].cast<T>() : fallback;
}

py::dict search_py(int n, int k, int w, int l, Edges chords, Edges external,
                   int cap, int target, int ms, Word seed, py::bytes state,
                   const py::dict& options) {
    Problem p{n,k,w,l,cap,target};
    p.joint = get(options,"joint",false);
    p.incremental = get(options,"incremental",std::int64_t(n)*w > 64);
    p.start = get(options,"start",p.start);
    p.method = get(options,"method",p.method);
    Word limit = get(options,"steps",Word{0});
    int restart = get(options,"restart",0);
    std::string bytes = state;
    Report result;
    {
        py::gil_scoped_release release;
        result = run(p,std::move(chords),std::move(external),ms,limit,seed,bytes,restart);
    }
    auto& c = result.stats;
    using namespace pybind11::literals;
    py::dict stats("total_steps"_a=result.total, "q"_a=result.q, "best_q"_a=result.best_q,
                   "threshold"_a=result.threshold, "restarts"_a=c.restarts,
                   "invalid"_a=c.rejected, "tabu"_a=c.tabu, "improvements"_a=c.improvements,
                   "chord_moves"_a=c.chord_moves, "long_moves"_a=c.long_moves,
                   "incremental"_a=c.incremental);
    return py::dict("diameter"_a=result.best.diameter, "chords"_a=result.best.chords,
                    "external"_a=result.best.external, "state"_a=py::bytes(result.checkpoint),
                    "steps"_a=c.steps, "accepted"_a=c.accepted, "stats"_a=stats);
}

}

void bind_search(py::module_& m) {
    using namespace gre::search;
    m.def("search", &search_py, py::arg("n"), py::arg("k"), py::arg("w"), py::arg("l"),
          py::arg("chords"), py::arg("external"), py::arg("cap"), py::arg("target"),
          py::arg("ms"), py::arg("seed"), py::arg("state") = py::bytes(""),
          py::arg("options") = py::dict());
    m.def("affine", &affine, py::arg("n"), py::arg("chords"), py::arg("l"),
          py::arg("target"), py::arg("limit"), py::call_guard<py::gil_scoped_release>());
    m.def("diameter", &diameter, py::arg("n"), py::arg("edges"), py::arg("method") = "auto",
          py::call_guard<py::gil_scoped_release>());
    m.def("within", &within, py::arg("n"), py::arg("edges"), py::arg("t"),
          py::call_guard<py::gil_scoped_release>());
}
