/**
 * @file search_walk.hpp
 * @brief Обратимые обмены рёбер и состояние возобновляемого поиска.
 *
 * Board хранит рабочие графы и оценку. Walk сохраняет снимки, состояние генератора и историю для
 * поиска с запретами.
 */

#pragma once
#include "search_score.hpp"
#include <array>
#include <chrono>
#include <cmath>

namespace gre::search {
/**
 * @brief Снимок переменных рёбер графа без фиксированных циклов.
 */
struct Snapshot {
    Edges chords, ///< Хорды одного колеса в локальной нумерации.
        external; ///< Межколёсные рёбра в общей нумерации вершин.
    /// Диаметр в рёбрах или -1, если снимок не содержит измеренного диаметра.
    int diameter = -1;
};

// Колёса сжимаем в вершины, кратности храним отдельно. Проверять
// связность заново нужно только при исчезновении последней связи.
/**
 * @brief Отслеживает связность после стягивания каждого колеса в одну вершину.
 *
 * Прямая связь двух слоёв исчезает при удалении последнего ребра между ними. Для одного и двух
 * слоёв достаточно ограничений на степени, поэтому вспомогательный граф не обновляется.
 */
struct Layers {
    /// Число колёс в полном наборе слоёв.
    int w;
    std::vector<int> multiplicity, ///< Кратности связей слоёв. Меньший индекс идёт первым.
        queue;                     ///< Очередь слоёв для проверки связности обходом в ширину.
    /// Метки посещённых слоёв для проверки связности.
    std::vector<bool> reached;
    /// Простой граф пар слоёв с положительной кратностью связи при числе слоёв больше двух.
    Graph adj;

    /**
     * @brief Выделяет память для графа слоёв без рёбер.
     *
     * @param[in] w Число слоёв.
     */
    explicit Layers(int w) : w(w), multiplicity(w * w), queue(w), reached(w), adj(w) {}

    /**
     * @brief Изменяет кратность связи двух слоёв.
     *
     * @param[in] a Первый слой.
     * @param[in] b Второй слой, отличный от первого.
     * @param[in] sign Значение +1 при добавлении внешнего ребра или -1 при удалении существующего.
     * @return Истина, если исчезло последнее учитываемое ребро между слоями.
     */
    bool edit(int a, int b, int sign) {
        if (w <= 2)
            return false;
        int& count = multiplicity[std::min(a, b) * w + std::max(a, b)];
        count += sign;
        if (!count) {
            adj.erase(a, b);
            return true;
        }
        if (count == 1 && sign > 0)
            adj.add(a, b);
        return false;
    }

    /**
     * @brief Проверяет достижимость всех слоёв из нулевого.
     *
     * @return Истина для одного или двух слоёв, а в остальных случаях при посещении всех слоёв
     *     обходом в ширину.
     */
    bool connected() {
        if (w <= 2)
            return true;
        std::fill(reached.begin(), reached.end(), false);
        queue[0] = 0;
        reached[0] = true;
        int end = 1;
        for (int i = 0; i < end && end < w; ++i)
            for (int x : adj.rows[queue[i]])
                if (!reached[x]) {
                    reached[x] = true;
                    queue[end++] = x;
                }
        return end == w;
    }
};

/**
 * @brief Циклический обмен концами двух или трёх рёбер с сохранением степеней.
 *
 * В каждом массиве участвуют первые count элементов. Обмен хорд задан в локальной нумерации и
 * повторяется во всех слоях. Для внешнего обмена используются общие номера вершин.
 */
struct Move {
    /// Признак обмена хорд в общем для всех слоёв колесе.
    bool internal = false;
    /// Число заменяемых рёбер.
    int count = 2;
    std::array<Edge, 3> before{}, ///< Рёбра, удаляемые при прямом ходе.
        after{};                  ///< Рёбра, добавляемые при прямом ходе.
};

/**
 * @brief Рабочее колесо, граф всех слоёв и вспомогательные данные для оценки ходов.
 *
 * Объект хранит ссылку на параметры задачи и собственные графы. Конструктор проверяет графы. Поиск
 * отдельно подготавливает оценку, когда известен лучший диаметр.
 */
struct Board {
    /// Ссылка на параметры задачи, которые должны существовать всё время работы с объектом.
    const Problem& p;
    Graph h, ///< Колесо, общее для всех слоёв.
        g;   ///< Граф из всех копий колеса и межколёсных рёбер.
    /// Данные о связности графа стянутых колёс.
    Layers layers;
    /// Оценка расстояний и рабочие буферы для графа всех слоёв.
    Score score;

    /**
     * @brief Создаёт копии одного колеса и соединяет их внешними рёбрами.
     *
     * @param[in] problem Проверенные параметры задачи, сохраняемые по ссылке.
     * @param[in] chords Хорды в локальной нумерации.
     * @param[in] external Межколёсные рёбра в общей нумерации.
     * @throws std::invalid_argument При неверных рёбрах, их количестве, нарушении степеней,
     *     превышении порога колеса в совместном поиске или несвязности слоёв.
     */
    Board(const Problem& problem, const Edges& chords, const Edges& external)
        : p(problem), h(make_wheel(p, chords)), g(p.size(), p.k + p.l), layers(p.w) {
        check(int(external.size()) == p.size() * p.l / 2, "Неверное количество межколёсных рёбер");
        if (p.joint && p.cap)
            check(h.within(p.cap), "Колесо превышает порог совместного поиска");
        for (int a = 0; a < p.w; ++a) {
            for (int u = 0; u < p.n; ++u)
                for (int v : h.rows[u])
                    if (u < v)
                        g.add(a * p.n + u, a * p.n + v);
        }
        for (auto [x, y] : external) {
            check(x / p.n != y / p.n, "Внешнее ребро внутри колеса");
            g.add(x, y);
            layers.edit(x / p.n, y / p.n, 1);
        }
        g.quota(p.k + p.l);
        check(layers.connected(), "Несвязный цилиндр");
    }

    /**
     * @brief Копирует переменные рёбра в независимый снимок.
     *
     * @param[in] d Сохраняемый диаметр или -1, если он не записывается.
     * @return Хорды, внешние рёбра и переданное значение диаметра.
     */
    Snapshot snapshot(int d) const {
        return {wheel_edges(h), external_edges(g, p.n), d};
    }

    /**
     * @brief Выполняет обмен или его отмену с обновлением вспомогательных данных.
     *
     * После исчезновения связи слоёв проверяется связность, а после совместного изменения хорд —
     * порог диаметра колеса. При неудачной проверке изменения остаются в графе. Для отклонения
     * хода вызывающий код должен выполнить обратный обмен.
     *
     * @param[in] m Предложенный обмен либо тот же обмен для отмены.
     * @param[in] undo Поменять местами удаляемые и добавляемые рёбра.
     * @return Истина при отмене или успешной проверке прямого хода, иначе ложь.
     */
    bool apply(const Move& m, bool undo) {
        bool may_split = false;
        // Remove the entire old set first, in either direction, before installing replacements.
        for (int sign : {-1, 1}) {
            const auto& edits = (sign < 0) != undo ? m.before : m.after;
            for (int i = 0; i < m.count; ++i) {
                auto [u, v] = edits[i];
                if (m.internal) {
                    if (sign < 0)
                        h.erase(u, v);
                    else
                        h.add(u, v);
                    for (int off = 0; off < p.size(); off += p.n)
                        score.edit(g, u + off, v + off, sign);
                } else {
                    may_split |= layers.edit(u / p.n, v / p.n, sign);
                    score.edit(g, u, v, sign);
                }
            }
        }
        if (undo)
            return true;
        if (may_split && !layers.connected())
            return false;
        return !m.internal || !p.joint || !p.cap || h.within(p.cap);
    }

    /**
     * @brief Выбирает второй конец изменяемого ребра, инцидентного вершине.
     *
     * @param[in] u Локальный индекс для хорды или общий индекс для внешнего ребра.
     * @param[in] inside Выбрать хорду при истинном значении или внешнее ребро при ложном.
     * @param[in,out] rng Генератор для выбора соседа и повторных попыток.
     * @pre У вершины есть хотя бы один сосед выбранного вида.
     * @return Номер соседа в той же системе нумерации, что и u.
     */
    int partner(int u, bool inside, Random& rng) const {
        if (inside) {
            const auto& row = h.rows[u];
            // Повторная выборка даёт равномерное распределение по хордам.
            int v;
            do {
                v = row[rng.pick(p.k)];
            } while (cycle(p.n, u, v));
            return v;
        }
        const auto& row = g.rows[u];
        int i = rng.pick(p.l);
        int start = u / p.n * p.n;
        // Neighbors in the same layer form a contiguous block of k entries in the sorted row.
        if (row[i] >= start)
            i += p.k;
        return row[i];
    }

    /**
     * @brief Ищет допустимый обмен за двадцать попыток или меньше, не меняя граф.
     *
     * В первых шести попытках допускается выбор дальней пары или обмен трёх рёбер. Проверяются
     * различие концов, отсутствие новых рёбер в исходном графе и принадлежность концов внешних
     * рёбер разным слоям. Связность и порог диаметра колеса проверяет apply().
     *
     * @param[out] move Предложенный обмен, пригодный для применения только при успехе.
     * @param[in,out] rng Генератор для выбора рёбер, ориентации и дальней пары.
     * @param[in] guided Использовать дальнюю пару в первых попытках.
     * @param[in] longer Пробовать обмен трёх рёбер при наличии хотя бы шести вершин.
     * @return Истина, если найден обмен, прошедший локальные проверки.
     */
    bool propose(Move& move, Random& rng, bool guided, bool longer) const {
        bool change_h = (p.w == 1 || p.joint) && p.k < p.n - 1;
        bool change_ext = p.w > 1 && p.l < p.n * (p.w - 1);
        if (!change_h && !change_ext)
            return false;
        for (int attempt = 0; attempt < 20; ++attempt) {
            bool internal = change_h && (!change_ext || rng.pick(4) == 0);
            move.internal = internal;
            const Graph& graph = internal ? h : g;
            int count = longer && attempt < 6 && graph.n >= 6 ? 3 : 2;
            move.count = count;
            int a = -1, b = -1;
            if (guided && attempt < 6 && score.current.q) {
                auto [u, v] = score.current.witness(rng);
                if (rng.pick(2))
                    v = g.rows[v][rng.pick(p.k + p.l)];
                // A guided pair from the full graph must be projected onto one wheel for a chord
                // edit.
                a = internal ? u % p.n : u;
                b = internal ? v % p.n : v;
            }
            // (u_i,v_i) -> (u_i,v_{i+1}) по циклу из двух или трёх рёбер.
            if (a < 0)
                a = rng.pick(graph.n);
            if (b < 0)
                b = rng.pick(graph.n);
            move.before[0] = {a, partner(a, internal, rng)};
            move.before[1] = {partner(b, internal, rng), b};
            if (count == 3) {
                int x = rng.pick(graph.n);
                move.before[2] = {x, partner(x, internal, rng)};
            }
            bool legal = true;
            for (int i = 0; i < count && legal; ++i) {
                auto [u, v] = move.before[i];
                int x = move.before[(i + 1) % count].second;
                if (u == x || graph.has(u, x) || (!internal && u / p.n == x / p.n))
                    legal = false;
                for (int j = 0; j < i; ++j) {
                    auto [s, z] = move.before[j];
                    if (s == u || s == v || z == u || z == v)
                        legal = false;
                }
                move.after[i] = {u, x};
            }
            if (legal)
                return true;
        }
        return false;
    }
};

/**
 * @brief Счётчики одного вызова run() без учёта предыдущих этапов поиска.
 */
struct Counters {
    Word steps = 0,       ///< Число итераций с учётом перезапусков и неудачных попыток.
        accepted = 0,     ///< Число принятых ходов.
        restarts = 0,     ///< Число перезапусков после серии шагов без улучшения.
        rejected = 0,     ///< Число неудачных попыток построить или применить допустимый ход.
        tabu = 0;         ///< Число ходов, отклонённых по списку запретов.
    Word chord_moves = 0, ///< Число оценённых обменов хорд.
        long_moves = 0,   ///< Число оценённых обменов трёх рёбер.
        improvements = 0, ///< Число строгих улучшений лучшего диаметра.
        incremental = 0;  ///< Число ходов, оценённых с локальным пересчётом.
};

/**
 * @brief Состояние поиска, передаваемое между вызовами.
 *
 * Снимки хранят переменные рёбра. При возобновлении поиска смежность и расстояния вычисляются
 * заново. Кольцевой буфер хранит удалённые рёбра для обнаружения обратных ходов.
 */
struct Walk {
    /// Генератор с возобновляемой последовательностью.
    Random rng;
    Snapshot current, ///< Текущий граф на момент сохранения состояния.
        best;         ///< Лучший граф, сохранённый в ходе поиска.
    Word total = 0,   ///< Общее число шагов с учётом возобновлений.
        stale = 0;    ///< Шаги с последней записи лучшего графа или перезапуска.
    /// Кольцевой буфер кодов удалённых рёбер. Ноль обозначает свободную ячейку.
    std::array<int, 24> forbidden{};
    /// Счётчик вставок для выбора ячейки по модулю размера буфера.
    Word cursor = 0;

    /**
     * @brief Инициализирует генератор при запуске или восстановлении поиска.
     *
     * @param[in] seed Начальное состояние генератора.
     */
    explicit Walk(Word seed) : rng{seed} {}

    /**
     * @brief Кодирует ребро для списка запретов независимо от ориентации.
     *
     * @param[in] e Ребро в локальной или общей нумерации.
     * @param[in] internal Признак хорды колеса.
     * @return Отрицательный код хорды или положительный код внешнего ребра.
     */
    int code(Edge e, bool internal) const {
        auto [u, v] = edge(e.first, e.second);
        int key = u * max_order + v + 1;
        return internal ? -key : key;
    }

    /**
     * @brief Проверяет, возвращает ли ход недавно удалённое ребро.
     *
     * @param[in] m Предложенный прямой ход.
     * @return Истина, если код добавляемого ребра есть в списке запретов.
     */
    bool tabu(const Move& m) const {
        for (int i = 0; i < m.count; ++i) {
            int k = code(m.after[i], m.internal);
            if (std::find(forbidden.begin(), forbidden.end(), k) != forbidden.end())
                return true;
        }
        return false;
    }

    /**
     * @brief Записывает удалённые рёбра принятого хода поверх самых старых записей.
     *
     * @param[in] m Принятый прямой ход.
     */
    void remember(const Move& m) {
        for (int i = 0; i < m.count; ++i)
            forbidden[cursor++ % forbidden.size()] = code(m.before[i], m.internal);
    }
};
}
