/**
 * @file search_score.hpp
 * @brief Оценка графа по числу пар, расстояние между которыми превышает порог.
 *
 * При пробном ходе можно заново вычислять достижимость либо отслеживать изменения числа путей
 * длины один и два при добавлении и удалении рёбер.
 */

#pragma once
#include "search_start.hpp"

namespace gre::search {
// Дальние пары в обеих ориентациях для наведения и q в одной
// ориентации для сравнения решений.
/**
 * @brief Хранит дальние пары в обеих ориентациях, а считает каждую пару один раз.
 *
 * Битовая таблица позволяет выбирать концы для направленного обмена. Чем меньше значение счётчика,
 * тем меньше пар нарушают ограничение на расстояние.
 */
struct Violations {
    int n = 0,      ///< Число вершин графа.
        stride = 0, ///< Длина строки таблицы дальних пар в словах.
        q = 0;      ///< Число неупорядоченных дальних пар.
    /// Маски удалённых сверх порога вершин в формате Graph::adj.
    Mask far;

    /**
     * @brief Устанавливает размеры таблицы по графу и обнуляет счётчик.
     *
     * При изменении размера прежние биты могут сохраниться. Перед заполнением нужно очистить
     * таблицу или полностью перезаписать её строки.
     *
     * @param[in] g Граф, задающий порядок и ширину строки.
     */
    void reset(const Graph& g) {
        n = g.n;
        stride = g.stride;
        far.resize(n * stride);
        q = 0;
    }

    /**
     * @brief Инвертирует обе ориентации пары при переходе через порог.
     *
     * @param[in] u Первая вершина.
     * @param[in] v Вторая вершина, отличная от первой.
     * @param[in] delta Значение +1 для новой дальней пары или -1 для пары, вернувшейся в пределы
     *     порога.
     */
    void toggle(int u, int v, int delta) {
        far[u * stride + v / 64] ^= bit(v);
        far[v * stride + u / 64] ^= bit(u);
        q += delta;
    }

    /**
     * @brief Выбирает дальнюю пару для направленного обмена.
     *
     * Сканирование начинается со случайной строки и случайного смещения в словах. В первом
     * ненулевом слове выбирается случайный установленный бит, задающий вторую вершину.
     *
     * @param[in,out] rng Генератор начальной позиции и номера установленного бита при
     *     положительном q.
     * @return Упорядоченная дальняя пара или (-1, -1) при нулевом q.
     * @throws std::logic_error Если счётчик ненулевой, а в таблице нет установленных битов.
     */
    Edge witness(Random& rng) const {
        if (!q)
            return {-1, -1};
        int u = rng.pick(n);
        int start = rng.pick(stride);
        for (int i = 0; i < n; ++i, u = (u + 1) % n) {
            for (int j = 0; j < stride; ++j) {
                int col = (start + j) % stride;
                Word bits = far[u * stride + col];
                if (bits) {
                    int rank = rng.pick(std::popcount(bits));
                    // Clearing the lowest set bit advances one place in the ordered list of
                    // endpoints.
                    while (rank--)
                        bits &= bits - 1;
                    return {u, 64 * col + std::countr_zero(bits)};
                }
            }
        }
        throw std::logic_error("Повреждён счётчик дальних пар");
    }
};

/**
 * @brief Поддерживает оценку расстояний для текущего и пробного графов.
 *
 * Перед изменениями вызывают prepare() для регулярного графа. При локальном пересчёте каждое
 * изменение ребра сразу влияет на оценку, а обратное изменение восстанавливает её. При полном
 * пересчёте пробная оценка хранится отдельно до вызова commit().
 */
struct Score {
    /// Наибольшее расстояние, при котором пара не считается дальней.
    int t = 0;
    bool local = false, ///< Признак локального пересчёта числа путей длины один и два.
        dense = false;  ///< Степень регулярного графа гарантирует отсутствие дальних пар.
    Violations current, ///< Дальние пары текущего графа.
        trial;          ///< Буфер для полного пересчёта дальних пар пробного графа.
    /// Треугольная таблица числа прямых рёбер и общих соседей для каждой пары.
    std::vector<std::uint16_t> cover;
    Mask seen, ///< Маски достижимости на текущем шаге для группы до 64 источников.
        next;  ///< Маски достижимости после распространения меток ещё на одно ребро.

    /**
     * @brief Пересчитывает число пар за пределами заданного порога.
     *
     * При пороге два берётся дополнение каждого замкнутого шара радиуса два. При большем пороге
     * метки источников распространяются до заданной глубины. В режиме dense достаточно нулевого
     * счётчика.
     *
     * @param[in] g Граф с теми же порядком и регулярной степенью, что и при вызове prepare().
     * @param[out] result Число нарушений и, кроме режима dense, обе ориентации каждой дальней
     *     пары.
     */
    void compute(const Graph& g, Violations& result) {
        result.reset(g);
        if (dense)
            return;
        const int n = g.n, width = g.stride;
        if (t == 2 && width == 1) {
            Word full = n == 64 ? ~Word{} : bit(n) - 1;
            for (int u = 0; u < n; ++u) {
                Word reachable = g.adj[u] | bit(u);
                for (int v : g.rows[u])
                    reachable |= g.adj[v];
                result.far[u] = full & ~reachable;
                result.q += std::popcount(result.far[u]);
            }
        } else if (t == 2) {
            g.balls2(result.far);
            for (int u = 0; u < n; ++u) {
                for (int j = 0; j < width; ++j) {
                    Word& bits = result.far[u * width + j];
                    bits = ~bits;
                    // Discard padding bits created by complementing the final word of a partial
                    // row.
                    if (j == width - 1 && n % 64)
                        bits &= bit(n) - 1;
                    result.q += std::popcount(bits);
                }
            }
        } else {
            seen.resize(n);
            next.resize(n);
            for (int col = 0; col < width; ++col) {
                int length = std::min(n - 64 * col, 64);
                Word full = length == 64 ? ~Word{} : bit(length) - 1;
                // Seed a column with reachability after one edge, including the source itself.
                for (int u = 0; u < n; ++u)
                    seen[u] = g.adj[u * width + col] | (u / 64 == col ? bit(u) : 0);
                for (int r = 1; r < t; ++r) {
                    Word common = full;
                    for (int u = 0; u < n; ++u) {
                        Word bits = seen[u];
                        if (bits != full)
                            for (int v : g.rows[u])
                                bits |= seen[v];
                        common &= bits;
                        next[u] = bits;
                    }
                    seen.swap(next);
                    if (common == full)
                        break;
                }
                for (int u = 0; u < n; ++u) {
                    Word bits = full & ~seen[u];
                    result.far[u * width + col] = bits;
                    result.q += std::popcount(bits);
                }
            }
        }
        // Every unreachable pair occurs in the rows of both endpoints.
        result.q /= 2;
    }

    // В треугольной таблице достаточно uint16 при n ≤ 4096.
    /**
     * @brief Находит счётчик путей для неупорядоченной пары в треугольной таблице.
     *
     * @param[in] u Первая вершина.
     * @param[in] v Вторая вершина, отличная от первой.
     * @pre Включён локальный пересчёт, индексы вершин допустимы.
     * @return Ссылка на элемент cover, действительная до замены хранилища.
     */
    std::uint16_t& count(int u, int v) {
        if (u > v)
            std::swap(u, v);
        return cover[v * (v - 1) / 2 + u];
    }

    /**
     * @brief Выбирает способ пересчёта и определяет текущие дальние пары.
     *
     * В регулярном графе по степени нулевой вершины можно установить, что все расстояния не
     * превышают двух. В остальных случаях при локальном пересчёте учитываются прямое ребро и
     * каждый общий сосед пары.
     *
     * @param[in] g Регулярный граф для оценки.
     * @param[in] threshold Порог расстояния, в поиске не меньше двух.
     * @param[in] incremental Запросить локальный пересчёт, если он применим.
     */
    void prepare(const Graph& g, int threshold, bool incremental) {
        t = threshold;
        dense = t >= 2 && 2 * int(g.rows[0].size()) >= g.n - 1;
        local = t == 2 && incremental && !dense;
        if (!local) {
            compute(g, current);
            return;
        }
        current.reset(g);
        std::fill(current.far.begin(), current.far.end(), 0);
        cover.assign(g.n * (g.n - 1) / 2, 0);
        for (int u = 0; u < g.n; ++u) {
            const auto& row = g.rows[u];
            for (int v : row)
                if (u < v)
                    ++count(u, v);
            for (int a = 0; a < int(row.size()); ++a)
                for (int b = 0; b < a; ++b)
                    ++count(row[a], row[b]);
        }
        for (int u = 0; u < g.n; ++u)
            for (int v = u + 1; v < g.n; ++v)
                if (!count(u, v))
                    current.toggle(u, v, 1);
    }

    /**
     * @brief Изменяет число путей и обновляет дальние пары при переходах через ноль.
     *
     * @param[in] u Первая вершина.
     * @param[in] v Вторая вершина, отличная от первой.
     * @param[in] sign Положительный знак добавляет путь, отрицательный удаляет существующий путь.
     * @pre Таблица локального пересчёта отражает состояние до изменения.
     */
    void change(int u, int v, int sign) {
        auto& value = count(u, v);
        if (sign > 0) {
            if (value++ == 0)
                current.toggle(u, v, -1);
        } else {
            if (--value == 0)
                current.toggle(u, v, 1);
        }
    }

    /**
     * @brief Изменяет ребро и при локальном пересчёте обновляет затронутые счётчики.
     *
     * @param[in,out] g Изменяемый граф.
     * @param[in] u Один конец ребра.
     * @param[in] v Другой конец ребра.
     * @param[in] sign Значение +1 для вставки отсутствующего ребра или -1 для удаления
     *     существующего.
     */
    void edit(Graph& g, int u, int v, int sign) {
        // Удаляем ребро перед просмотром соседей, добавляем после него.
        if (sign < 0)
            g.erase(u, v);
        // Scan with the edited edge absent so each neighbor supplies a genuine two-edge path.
        if (local) {
            change(u, v, sign);
            for (int x : g.rows[u])
                change(x, v, sign);
            for (int x : g.rows[v])
                change(x, u, sign);
        }
        if (sign > 0)
            g.add(u, v);
    }

    /**
     * @brief Оценивает завершённый пробный ход, при необходимости заполняя буфер trial.
     *
     * @param[in] g Граф после всех изменений хода.
     * @return Число неупорядоченных дальних пар.
     */
    int evaluate(const Graph& g) {
        if (local || dense)
            return current.q;
        compute(g, trial);
        return trial.q;
    }

    /**
     * @brief Принимает результат последнего полного пересчёта.
     *
     * При локальном пересчёте оценка уже обновлена. В режиме dense она остаётся нулевой.
     */
    void commit() {
        if (!local && !dense)
            std::swap(current, trial);
    }
};
}
