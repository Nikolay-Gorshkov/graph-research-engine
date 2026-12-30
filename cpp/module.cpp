/**
 * @file module.cpp
 * @brief Собирает расширение Python `_native` из включённых при компиляции модулей.
 *
 * Макросы `GRE_exact` и `GRE_search` независимо управляют регистрацией двух групп
 * функций в одном модуле pybind11.
 */

/**
 * @namespace gre
 * @brief Алгоритмы точного перебора и поиска графов с малым диаметром.
 */

#include <pybind11/pybind11.h>
#include "free_witness.hpp"
#include "free_construct.hpp"
#include "free_complete.hpp"
#include "free_cuts.hpp"
#include "free_repeats.hpp"
namespace py = pybind11;
void bind_exact(py::module_&);
void bind_search(py::module_&);

/// @brief Задаёт описание модуля Python и регистрирует доступные в этой сборке алгоритмы.
/// @param[in,out] m Модуль, в который добавляются описание и функции.
PYBIND11_MODULE(_native, m) {
    m.doc() = "Graph Research Engine native algorithms";
    m.attr("free_construction_kinds") = gre::witness::construction_kinds;
    m.def("free_odd_wheel", &gre::witness::odd_wheel,
          "Checked two-row construction with one deleted position.");
    m.def("free_diameter", &gre::witness::diameter,
          "Check a complete free graph, zero on failure.");
    m.def("free_construction", &gre::witness::construction,
          "Diameter of a fixed construction, zero on failure.");
    m.def("free_complete_layers", &gre::witness::complete_layers,
          "Build and verify two complete layers per cylinder.");
    m.def("free_repeats_verified", &gre::repeats::verified, py::call_guard<py::gil_scoped_release>(),
          "Replay the five-wheel obstruction within the given time budget.");
    m.def("free_cuts_verified", &free_cuts_verified,
          "Verify the cut obstruction for the three-layer cylinder.");
#ifdef GRE_exact
    bind_exact(m);
#endif
#ifdef GRE_search
    bind_search(m);
#endif
}
