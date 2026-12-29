/**
 * @file search.cpp
 * @brief Привязки поиска и проверки диаметра к Python через pybind11.
 *
 * Параметры Python преобразуются в значения C++ до освобождения глобальной блокировки
 * интерпретатора. После расчёта из результата формируется словарь Python.
 */

#include "search_run.hpp"
#include "search_affine.hpp"
#include "voltage.hpp"
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
namespace gre::search {
/**
 * @brief Вычисляет диаметр графа выбранным методом.
 *
 * @param[in] n Число вершин.
 * @param[in] edges Неориентированные рёбра в нумерации с нуля.
 * @param[in] method Режим auto для автоматического выбора, bit для групп источников или bfs для
 *     обхода из каждой вершины.
 * @return Диаметр в рёбрах или -1 для несвязного графа.
 * @throws std::invalid_argument При ошибке построения графа или неизвестном методе.
 */
int diameter(int n, const Edges& edges, const std::string& method) {
    Graph g(n, edges);
    if (method == "auto")
        return g.diameter();
    if (method == "bit")
        return g.parallel_bfs();
    if (method == "bfs")
        return g.bfs();
    throw std::invalid_argument("Метод диаметра должен быть auto, bit или bfs");
}

/**
 * @brief Проверяет, укладывается ли диаметр графа в заданную границу.
 *
 * @param[in] n Число вершин.
 * @param[in] edges Неориентированные рёбра в нумерации с нуля.
 * @param[in] t Максимальное допустимое расстояние в рёбрах.
 * @return Истина для связного графа с диаметром не больше t.
 * @throws std::invalid_argument При неверном порядке графа или недопустимом ребре.
 */
bool within(int n, const Edges& edges, int t) {
    return Graph(n, edges).within(t);
}

/**
 * @brief Извлекает параметр Python с преобразованием к указанному типу.
 *
 * @tparam T Тип результата в C++.
 * @param[in] options Словарь параметров Python.
 * @param[in] key Имя параметра.
 * @param[in] fallback Значение при отсутствии ключа.
 * @return Преобразованное значение по ключу либо значение по умолчанию.
 */
template <class T> T get(const py::dict& options, const char* key, T fallback) {
    return options.contains(key) ? options[key].cast<T>() : fallback;
}

/**
 * @brief Преобразует аргументы Python, вызывает поиск и упаковывает результат.
 *
 * При отсутствии ключа incremental локальный пересчёт запрашивается для графов более чем с 64
 * вершинами. Блокировка интерпретатора освобождается на время вызова run().
 *
 * @param[in] n Порядок одного колеса.
 * @param[in] k Степень вершины внутри колеса.
 * @param[in] w Число колёс.
 * @param[in] l Внешняя степень каждой вершины.
 * @param[in] chords Начальные хорды или фиксированное колесо для сверки при продолжении.
 * @param[in] external Начальные межколёсные рёбра в общей нумерации.
 * @param[in] cap Предел диаметра колеса при совместном поиске. Ноль снимает ограничение.
 * @param[in] target Целевой диаметр. Ноль отключает остановку по цели.
 * @param[in] ms Бюджет времени в миллисекундах.
 * @param[in] seed Начальное состояние генератора нового поиска.
 * @param[in] state Двоичная контрольная точка или пустая строка байтов для нового запуска.
 * @param[in] options Словарь с необязательными ключами joint, incremental, start, method, steps и
 *     restart.
 * @return Словарь с диаметром и рёбрами лучшего графа, контрольной точкой, числом шагов и принятых
 *     ходов, а также вложенной статистикой.
 * @throws std::invalid_argument Если run() отклоняет параметры, исходный граф или контрольную
 *     точку.
 */
py::dict search_py(int n, int k, int w, int l, Edges chords, Edges external, int cap, int target,
                   int ms, Word seed, py::bytes state, const py::dict& options) {
    Problem p{n, k, w, l, cap, target};
    p.joint = get(options, "joint", false);
    p.incremental = get(options, "incremental", std::int64_t(n) * w > 64);
    p.start = get(options, "start", p.start);
    p.method = get(options, "method", p.method);
    Word limit = get(options, "steps", Word{0});
    int restart = get(options, "restart", 0);
    // Copy the checkpoint, including embedded zero bytes, while the Python lock is held.
    std::string bytes = state;
    Report result;
    {
        py::gil_scoped_release release;
        result = run(p, std::move(chords), std::move(external), ms, limit, seed, bytes, restart);
    }
    auto& c = result.stats;
    using namespace pybind11::literals;
    py::dict stats("total_steps"_a = result.total, "q"_a = result.q, "best_q"_a = result.best_q,
                   "threshold"_a = result.threshold, "restarts"_a = c.restarts,
                   "invalid"_a = c.rejected, "tabu"_a = c.tabu, "improvements"_a = c.improvements,
                   "chord_moves"_a = c.chord_moves, "long_moves"_a = c.long_moves,
                   "incremental"_a = c.incremental);
    return py::dict("diameter"_a = result.best.diameter, "chords"_a = result.best.chords,
                    "external"_a = result.best.external, "state"_a = py::bytes(result.checkpoint),
                    "steps"_a = c.steps, "accepted"_a = c.accepted, "stats"_a = stats);
}

}

/**
 * @brief Регистрирует функции поиска, аффинного построения и проверки расстояний.
 *
 * Привязки affine, diameter и within освобождают блокировку интерпретатора на время расчёта. Для
 * search границы освобождения блокировки заданы в search_py().
 *
 * @param[in,out] m Модуль Python, в который добавляются функции.
 */
void bind_search(py::module_& m) {
    using namespace gre::search;
    m.def(
        "plane_groups",
        [](int q) {
            std::vector<int> flip;
            if (q < 3 || q > 36)
                throw std::invalid_argument("Для основания порядка 3q² требуется 3 ≤ q ≤ 36");
            auto chords = double_start::three_groups(3 * q * q, 2 * q, &flip);
            return std::make_pair(std::move(chords), std::move(flip));
        },
        py::arg("q"), py::call_guard<py::gil_scoped_release>());
    m.def("search", &search_py, py::arg("n"), py::arg("k"), py::arg("w"), py::arg("l"),
          py::arg("chords"), py::arg("external"), py::arg("cap"), py::arg("target"), py::arg("ms"),
          py::arg("seed"), py::arg("state") = py::bytes(""), py::arg("options") = py::dict());
    m.def("affine", &affine, py::arg("n"), py::arg("chords"), py::arg("l"), py::arg("target"),
          py::arg("limit"), py::call_guard<py::gil_scoped_release>());
    m.def("voltage", &voltage, py::arg("n"), py::arg("k"), py::arg("w"), py::arg("chords"),
          py::arg("target"), py::arg("steps"), py::arg("seed"),
          py::call_guard<py::gil_scoped_release>());
    m.def("diameter", &diameter, py::arg("n"), py::arg("edges"), py::arg("method") = "auto",
          py::call_guard<py::gil_scoped_release>());
    m.def("within", &within, py::arg("n"), py::arg("edges"), py::arg("t"),
          py::call_guard<py::gil_scoped_release>());
}
