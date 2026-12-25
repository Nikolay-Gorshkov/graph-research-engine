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
namespace py = pybind11;
void bind_exact(py::module_&);
void bind_search(py::module_&);

/// @brief Задаёт описание модуля Python и регистрирует доступные в этой сборке алгоритмы.
/// @param[in,out] m Модуль, в который добавляются описание и функции.
PYBIND11_MODULE(_native, m) {
    m.doc() = "Graph Research Engine native algorithms";
#ifdef GRE_exact
    bind_exact(m);
#endif
#ifdef GRE_search
    bind_search(m);
#endif
}
