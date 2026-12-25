#include <pybind11/pybind11.h>
namespace py = pybind11;
void bind_exact(py::module_ &);
void bind_search(py::module_ &);
PYBIND11_MODULE(_native, m) {
    m.doc() = "Graph Research Engine native algorithms";
#ifdef GRE_exact
    bind_exact(m);
#endif
#ifdef GRE_search
    bind_search(m);
#endif
}
