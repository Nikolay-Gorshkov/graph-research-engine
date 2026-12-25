/**
 * @file exact_burnside.hpp
 * @brief Выполняет независимую проверку числа классов по лемме Бёрнсайда.
 *
 * Набор рёбер, неподвижный при заданной перестановке, состоит из целых орбит рёбер.
 * Среднее число таких наборов по всем элементам группы даёт число классов эквивалентности.
 */

#pragma once
#include "exact_graph.hpp"
#include <map>

namespace exact {
// Проверка малых областей независимо от порядка построения, якоря,
// канонизатора и отсечений по расстояниям основного поиска.
/**
 * @brief Считает размеченные решения, неподвижные при отдельных симметриях малой задачи.
 *
 * Счётчик хранит ссылку на Problem и собственные рабочий граф, квоты и орбиты рёбер.
 * Рекурсия добавляет или исключает сразу всю орбиту. Расстояния проверяются отдельно
 * от основного поиска с помощью очереди.
 */
class Burnside {
    /// @brief Орбита допустимой пары, все рёбра которой выбираются или исключаются вместе.
    struct Orbit {
        Edges pairs;                                ///< Неориентированные рёбра орбиты.
        std::vector<std::pair<int, int>> incidence; ///< Вершины и вклад орбиты в их степени.
    };
    const Problem& p;           ///< Общая для всех перестановок задача.
    const int limit;            ///< Предельная глубина обхода в ширину.
    Rows graph;                 ///< Фиксированный граф с выбранными орбитами.
    std::array<int, 64> need{}, ///< Остаток квоты каждой вершины.
        available{};            ///< Вклад ещё не рассмотренных орбит.
    std::vector<Orbit> orbits;  ///< Орбиты для текущей перестановки.

    // Обход очередью, без битового фронта основного алгоритма.
    /**
     * @brief Проверяет готовый граф поиском в ширину с очередью.
     *
     * Если порог не меньше числа вершин минус один, достаточно проверить связность
     * из одной вершины. Иначе обход запускается из каждой вершины до заданной глубины.
     *
     * @return Истина, если граф связен и диаметр не превышает порога.
     */
    bool within() const {
        for (int u = 0; u < p.size; ++u) {
            std::array<int, 64> dist, queue;
            std::fill_n(dist.begin(), p.size, -1);
            dist[u] = 0;
            queue[0] = u;
            int head = 0, tail = 1;
            while (head < tail) {
                int i = queue[head++];
                if (dist[i] >= limit)
                    break;
                U row = graph[i];
                while (row) {
                    int j = pop(row);
                    if (dist[j] != -1)
                        continue;
                    dist[j] = dist[i] + 1;
                    queue[tail++] = j;
                }
            }
            if (tail < p.size)
                return false;
            if (limit >= p.size - 1)
                break; // достаточно проверки связности
        }
        return true;
    }

    /**
     * @brief Перебирает варианты включения оставшихся орбит рёбер.
     *
     * Исключить орбиту можно, если оставшихся рёбер достаточно для выполнения квот.
     * Включить орбиту можно, если она не превышает квоту ни одной вершины. При обычном
     * возврате функция восстанавливает рабочий граф и оба массива квот.
     *
     * @param[in] idx Индекс очередной орбиты.
     * @return Число допустимых способов завершить текущий выбор.
     * @throws std::length_error Если общее число посещённых узлов превышает 50 миллионов.
     */
    U count(std::size_t idx) {
        if (++nodes > 50'000'000)
            throw std::length_error(
                "Превышен бюджет независимого контроля Бёрнсайда (50 млн узлов)");
        if (idx == orbits.size())
            return within();
        const auto& orbit = orbits[idx];
        bool yes = true, no = true;
        for (auto [u, d] : orbit.incidence) {
            // Both branches have one fewer undecided orbit.
            available[u] -= d;
            yes &= need[u] >= d;
            no &= need[u] <= available[u];
        }
        U result = no ? count(idx + 1) : 0;
        if (yes) {
            for (auto [u, d] : orbit.incidence)
                need[u] -= d;
            for (auto [i, j] : orbit.pairs)
                join(graph, i, j);
            result += count(idx + 1);
            for (auto [i, j] : orbit.pairs)
                erase(graph, i, j);
            for (auto [u, d] : orbit.incidence)
                need[u] += d;
        }
        for (auto [u, d] : orbit.incidence)
            available[u] += d;
        return result;
    }

    /**
     * @brief Разбивает допустимые пары на орбиты и считает их допустимые объединения.
     * @param[in] g Перестановка вершин, сохраняющая фиксированный граф и допустимые пары.
     * @return Число размеченных решений, неподвижных при перестановке @p g.
     * @throws std::length_error При превышении общего лимита узлов.
     */
    U fixed(const std::array<int, 64>& g) {
        Rows left = p.allowed;
        orbits.clear();
        for (int u = 0; u < p.size; ++u) {
            need[u] = p.quota;
            available[u] = std::popcount(p.allowed[u]);
            while (left[u]) {
                int i = u, j = first(left[u]);
                Orbit& o = orbits.emplace_back();
                std::array<int, 64> multiplicity{};
                while (left[i] & bit(j)) {
                    // Removing both orientations also closes an orbit that swaps endpoints.
                    erase(left, i, j);
                    o.pairs.emplace_back(i, j);
                    ++multiplicity[i];
                    ++multiplicity[j];
                    i = g[i];
                    j = g[j];
                }
                for (int k = 0; k < p.size; ++k)
                    if (multiplicity[k])
                        o.incidence.emplace_back(k, multiplicity[k]);
            }
        }
        return count(0);
    }

public:
    U nodes = 0; ///< Суммарное число рекурсивных вызовов для всех перестановок.

    /**
     * @brief Инициализирует счётчик копией фиксированной части графа.
     * @param[in] p Проверенная задача, которая должна существовать дольше счётчика.
     * @param[in] threshold Верхняя граница диаметра в рёбрах. Ноль оставляет проверку связности.
     * @throws std::invalid_argument При отрицательном пороге или числе колёс больше восьми.
     */
    Burnside(const Problem& p, int threshold)
        : p(p), limit(threshold ? threshold : p.size), graph(p.base) {
        require(threshold >= 0 && p.w <= 8, "Для контроля Бёрнсайда нужны ceiling ≥ 0 и W ≤ 8");
    }

    /**
     * @brief Считает неподвижные решения для всех элементов группы, начиная с тождественного.
     *
     * Для одного колеса сначала идут повороты, затем отражения. Для нескольких колёс
     * перестановки следуют в лексикографическом порядке. Перестановки одинакового
     * циклового типа используют общий результат подсчёта.
     *
     * @return По одному числу на элемент группы. Первое число учитывает все размеченные решения.
     * @throws std::length_error При превышении общего лимита в 50 миллионов узлов.
     */
    std::vector<U> run() {
        std::vector<U> result;
        std::array<int, 64> g{};
        if (p.w == 1) {
            for (int d : {1, -1})
                for (int r = 0; r < p.n; ++r) {
                    for (int i = 0; i < p.n; ++i)
                        g[i] = (r + d * i + p.n) % p.n;
                    result.push_back(fixed(g));
                }
        } else {
            // Сопряжённые перестановки копий имеют равное число неподвижных
            // наборов. Выдаём по одному элементу результата на каждую перестановку.
            std::vector<int> perm(p.w);
            std::iota(perm.begin(), perm.end(), 0);
            std::map<std::vector<int>, U> memo;
            do {
                std::vector<int> type(p.w + 1);
                U unvisited = low(p.w);
                while (unvisited) {
                    int i = first(unvisited), length = 0;
                    while (unvisited & bit(i)) {
                        ++length;
                        unvisited &= ~bit(i);
                        i = perm[i];
                    }
                    // Cycle lengths determine conjugacy classes of wheel permutations.
                    ++type[length];
                }
                if (!memo.contains(type)) {
                    for (int i = 0; i < p.size; ++i)
                        g[i] = perm[i / p.n] * p.n + i % p.n;
                    memo[type] = fixed(g);
                }
                result.push_back(memo[type]);
            } while (std::next_permutation(perm.begin(), perm.end()));
        }
        return result;
    }
};
} // namespace exact
