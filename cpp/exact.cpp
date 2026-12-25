/**
 * @file exact.cpp
 * @brief Предоставляет Python доступ к точному поиску и операциям с симметриями.
 *
 * Здесь параметры Python преобразуются в данные поиска, а результаты обхода и
 * независимого подсчёта по лемме Бёрнсайда упаковываются в словари.
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "exact_dfs.hpp"
#include "exact_burnside.hpp"

namespace py = pybind11;
namespace exact {
using namespace pybind11::literals;

/**
 * @brief Запускает или продолжает точный поиск до исчерпания области или бюджета.
 *
 * Перед освобождением глобальной блокировки интерпретатора (GIL) функция копирует
 * параметры и контрольную точку. Она вновь захватывает GIL перед созданием словаря.
 * Каждый вызов возвращает только решения и статистику текущего отрезка обхода.
 *
 * @param[in] n Число вершин в одном колесе.
 * @param[in] k Требуемая степень вершины внутри колеса.
 * @param[in] w Число колёс.
 * @param[in] l Число внешних рёбер на вершину.
 * @param[in] chords Хорды фиксированного колеса. При одном колесе список пуст.
 * @param[in] ceiling Положительная верхняя граница диаметра в рёбрах.
 * @param[in] ms Бюджет времени в миллисекундах. При нуле срок проверяется после первого шага.
 * @param[in] limit Положительный предел числа решений в ответе.
 * @param[in] state Двоичная контрольная точка или пустая строка байтов для начала поиска.
 * @param[in] options Флаги `symmetry`, `anchor`, `prune`, `all`, лимит узлов `nodes`
 *                    и ограничение на длину якорной хорды `anchor_length`.
 * @return Словарь с признаком завершения `done`, контрольной точкой `state`, парами
 *         «диаметр и добавленные рёбра» в `solutions`, счётчиками `nodes`, `leaves`,
 *         `pruned` и подробной статистикой `stats`.
 * @throws std::invalid_argument Если параметры задачи, лимиты или контрольная точка
 *                               не проходят проверку.
 */
py::dict solve(int n, int k, int w, int l, const Edges& chords, int ceiling, int ms, int limit,
               const py::bytes& state, const py::dict& options) {
    auto flag = [&](const char* key, bool def) {
        return options.contains(key) ? options[key].cast<bool>() : def;
    };
    Options opt{flag("symmetry", true), flag("anchor", true), flag("prune", true),
                flag("all", false)};
    if (options.contains("nodes"))
        opt.node_limit = options["nodes"].cast<U>();
    if (options.contains("anchor_length"))
        opt.anchor_length = options["anchor_length"].cast<int>();
    std::string bytes = state;
    py::gil_scoped_release release;
    Problem p(n, k, w, l, chords);
    Engine dfs(p, ceiling, opt, bytes);
    dfs.run(ms, limit);
    bytes = dfs.save();
    const auto& c = dfs.counts;
    py::gil_scoped_acquire acquire;
    auto stats = py::dict("quota"_a = c.quota, "bound"_a = c.bound, "symmetry"_a = c.symmetry,
                          "distance"_a = c.distance, "parity"_a = c.parity,
                          "repeated"_a = c.repeated, "forced"_a = c.forced, "roots"_a = c.roots,
                          "ceiling"_a = dfs.ceiling, "anchor_length"_a = opt.anchor_length);
    return py::dict("done"_a = dfs.done(), "state"_a = py::bytes(bytes),
                    "solutions"_a = dfs.solutions, "nodes"_a = c.nodes, "leaves"_a = c.leaves,
                    "pruned"_a = c.pruned(), "stats"_a = stats);
}

/**
 * @brief Регистрирует функции точного поиска и анализа симметрий в модуле Python.
 *
 * Функция `exact` выполняет часть обхода. Функция `burnside` возвращает числа
 * неподвижных наборов, их среднее по группе и число размеченных решений.
 * Функция `canon` строит канонический список рёбер. Функция `symmetry_info`
 * также вычисляет порядки группы и стабилизатора и размер орбиты при числе
 * колёс не более 20.
 *
 * @param[in,out] m Модуль pybind11, в который добавляются функции.
 */
void bind(py::module_& m) {
    m.def("exact", &solve, "n"_a, "k"_a, "w"_a, "l"_a, "chords"_a, "ceiling"_a, "ms"_a, "limit"_a,
          "state"_a = py::bytes(), "options"_a = py::dict());
    m.def(
        "burnside",
        [](int n, int k, int w, int l, const Edges& chords, int ceiling) {
            py::gil_scoped_release release;
            Problem p(n, k, w, l, chords);
            Burnside counter(p, ceiling);
            auto fixed = counter.run();
            U sum = std::accumulate(fixed.begin(), fixed.end(), U{});
            // Burnside gives an integer orbit count only if the group order divides the sum.
            if (sum % fixed.size())
                throw std::logic_error("Сумма Бёрнсайда не делится на порядок группы");
            py::gil_scoped_acquire acquire;
            return py::dict("classes"_a = sum / fixed.size(), "labeled"_a = fixed.front(),
                            "group"_a = fixed.size(), "fixed"_a = fixed, "nodes"_a = counter.nodes);
        },
        "n"_a, "k"_a, "w"_a, "l"_a, "chords"_a, "ceiling"_a = 0);
    m.def(
        "canon",
        [](int n, int w, Edges edges) {
            normalize(n, w, edges);
            return canonical(n, w, edges).edges;
        },
        "n"_a, "w"_a, "edges"_a, py::call_guard<py::gil_scoped_release>());
    m.def(
        "symmetry_info",
        [](int n, int w, Edges edges) {
            py::gil_scoped_release release;
            normalize(n, w, edges);
            require(w <= 20, "Для подсчёта стабилизатора требуется W ≤ 20");
            auto c = canonical(n, w, edges);
            // The action is dihedral for one cycle and permutes whole copies otherwise.
            U group = w == 1 ? 2 * n : factorial(w);
            py::gil_scoped_acquire acquire;
            return py::dict("canonical"_a = c.edges, "group"_a = group,
                            "stabilizer"_a = c.stabilizer, "orbit"_a = group / c.stabilizer);
        },
        "n"_a, "w"_a, "edges"_a);
}
} // namespace exact

/**
 * @brief Подключает регистрацию точных алгоритмов к инициализатору расширения.
 * @param[in,out] m Создаваемый модуль Python.
 */
void bind_exact(py::module_& m) {
    exact::bind(m);
}
