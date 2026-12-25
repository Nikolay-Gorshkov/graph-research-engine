/**
 * @file search_graph.hpp
 * @brief Представление графа и проверка ограничений на расстояния.
 *
 * Вершины нумеруются с нуля. Обходы используют упорядоченные списки соседей, а операции над
 * множествами вершин — битовые строки матрицы смежности.
 */

#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/// Построение регулярных колёс и цилиндров, вычисление диаметра и поиск с сохранением состояния.
namespace gre::search {
/// Пара концов ребра. При обмене важна ориентация пары.
using Edge = std::pair<int, int>;
/// Список рёбер в виде пар индексов.
using Edges = std::vector<Edge>;
/// Слово для хранения 64 битов маски или беззнакового счётчика.
using Word = std::uint64_t;
/// Компактный индекс вершины в списке соседей.
using Vertex = std::uint16_t;
/// Массив битовых множеств с заданным числом слов в строке.
using Mask = std::vector<Word>;
/// Максимальное число вершин графа с учётом всех слоёв.
constexpr int max_order = 4096;

/**
 * @brief Проверяет условие допустимости входных данных или графа.
 *
 * @param[in] valid Результат проверки условия.
 * @param[in] message Сообщение об ошибке.
 * @throws std::invalid_argument Если условие не выполнено.
 */
inline void check(bool valid, const char* message) {
    if (!valid)
        throw std::invalid_argument(message);
}

/**
 * @brief Проверяет порядок графа перед выделением памяти.
 *
 * @param[in] n Число вершин.
 * @return Проверенное число вершин.
 * @throws std::invalid_argument Если число вершин выходит за пределы от 1 до max_order.
 */
inline int order(int n) {
    check(n > 0 && n <= max_order, "Число вершин должно быть от 1 до 4096");
    return n;
}

/**
 * @brief Находит позицию бита внутри 64-разрядного слова.
 *
 * @param[in] i Индекс в битовом множестве.
 * @return Маска с единственным установленным битом на позиции @c (i%64).
 */
inline Word bit(int i) {
    return Word{1} << (i & 63);
}

/**
 * @brief Упорядочивает концы неориентированного ребра.
 *
 * @param[in] u Первая вершина.
 * @param[in] v Вторая вершина.
 * @return Пара индексов в неубывающем порядке.
 */
inline Edge edge(int u, int v) {
    return {std::min(u, v), std::max(u, v)};
}

// Порядок соседей детерминирован и не меняется при откате.
/**
 * @brief Простой неориентированный граф с двумя представлениями смежности.
 *
 * Граф хранит собственные списки соседей и битовую матрицу. Сортировка списков восстанавливает
 * прежний порядок обхода после отмены хода. Методы add() и erase() меняют обе ориентации ребра.
 * Для операций без проверки границ нужны допустимые индексы вершин.
 */
struct Graph {
    int n,      ///< Число вершин графа.
        stride; ///< Длина строки битовой матрицы смежности в словах.
    /// Списки соседей по возрастанию индексов.
    std::vector<std::vector<Vertex>> rows;
    /// Битовая матрица смежности. Строка u начинается со слова u * stride.
    Mask adj;

    /**
     * @brief Создаёт граф без рёбер.
     *
     * @param[in] size Число вершин.
     * @param[in] degree Начальная вместимость каждого списка соседей.
     * @throws std::invalid_argument Если порядок графа вне допустимого диапазона.
     */
    explicit Graph(int size, int degree = 0)
        : n(order(size)), stride((n + 63) / 64), rows(n), adj(n * stride) {
        if (degree)
            for (auto& row : rows)
                row.reserve(degree);
    }

    /**
     * @brief Строит граф по списку неориентированных рёбер.
     *
     * @param[in] size Число вершин.
     * @param[in] edges Рёбра, каждое из которых задано один раз.
     * @throws std::invalid_argument Если порядок графа недопустим или add() отклоняет ребро.
     */
    Graph(int size, const Edges& edges) : Graph(size) {
        for (auto [u, v] : edges)
            add(u, v);
    }

    /**
     * @brief Проверяет смежность двух вершин по битовой матрице.
     *
     * @param[in] u Индекс строки.
     * @param[in] v Индекс столбца.
     * @return Истина, если вершины смежны.
     */
    bool has(int u, int v) const {
        return (adj[u * stride + v / 64] & bit(v)) != 0;
    }

    /**
     * @brief Добавляет соседа в одну строку и устанавливает соответствующий бит.
     *
     * @param[in] u Изменяемая вершина.
     * @param[in] v Добавляемый сосед.
     * @pre В строке u нет вершины v.
     */
    void add_dir(int u, int v) {
        auto& row = rows[u];
        if (row.empty() || row.back() < v)
            row.push_back(v);
        else
            row.insert(std::lower_bound(row.begin(), row.end(), v), v);
        adj[u * stride + v / 64] |= bit(v);
    }

    /**
     * @brief Проверяет ребро и добавляет его в обеих ориентациях.
     *
     * @param[in] u Один конец ребра.
     * @param[in] v Другой конец ребра.
     * @throws std::invalid_argument При неверном индексе вершины, петле или повторном ребре.
     */
    void add(int u, int v) {
        check(0 <= u && u < n && 0 <= v && v < n && u != v, "Петля или неверная вершина");
        check(!has(u, v), "Повтор ребра");
        add_dir(u, v);
        add_dir(v, u);
    }

    /**
     * @brief Удаляет соседа из одной строки и сбрасывает соответствующий бит.
     *
     * @param[in] u Изменяемая вершина.
     * @param[in] v Удаляемый сосед.
     * @pre Строка u содержит вершину v.
     */
    void erase_dir(int u, int v) {
        auto& row = rows[u];
        row.erase(std::lower_bound(row.begin(), row.end(), v));
        adj[u * stride + v / 64] &= ~bit(v);
    }

    /**
     * @brief Удаляет обе ориентации ребра.
     *
     * @param[in] u Один конец ребра.
     * @param[in] v Другой конец ребра.
     * @pre Ребро между u и v существует.
     */
    void erase(int u, int v) {
        erase_dir(u, v);
        erase_dir(v, u);
    }

    /**
     * @brief Проверяет регулярность графа с заданной степенью.
     *
     * @param[in] degree Требуемая степень вершин.
     * @throws std::invalid_argument Если степень хотя бы одной вершины отличается от заданной.
     */
    void quota(int degree) const {
        for (const auto& row : rows)
            check(int(row.size()) == degree, "Нарушена квота вершины");
    }

    // t < 0: полный диаметр. Иначе -1 означает также нарушение порога.
    /**
     * @brief Выполняет поиск в ширину из каждой вершины.
     *
     * Расстояние до последней найденной вершины равно эксцентриситету источника. Если к моменту
     * обработки предельного уровня найдены ещё не все вершины, проверка завершается досрочно.
     *
     * @param[in] t Предельное расстояние в рёбрах. Отрицательное значение снимает ограничение.
     * @return Диаметр графа или -1 при несвязности либо превышении предела.
     */
    int bfs(int t = -1) const {
        std::vector<int> queue(n), dist(n);
        int result = 0;
        for (int s = 0; s < n; ++s) {
            std::fill(dist.begin(), dist.end(), -1);
            dist[s] = 0;
            queue[0] = s;
            int end = 1;
            for (int head = 0; head < end && end < n; ++head) {
                int u = queue[head];
                if (dist[u] == t)
                    return -1;
                for (int v : rows[u])
                    if (dist[v] < 0) {
                        dist[v] = dist[u] + 1;
                        queue[end++] = v;
                    }
            }
            if (end != n)
                return -1;
            result = std::max(result, dist[queue[n - 1]]);
        }
        return result;
    }

    // За один шаг распространяем до 64 независимых меток источников.
    /**
     * @brief Обрабатывает до 64 источников за один поиск в ширину.
     *
     * За один раунд метки источников распространяются на одно ребро. Обход завершён, когда в
     * каждой вершине есть все метки группы. Если метки перестали меняться раньше, граф несвязен.
     *
     * @param[in] t Предельное расстояние в рёбрах. Отрицательное значение снимает ограничение.
     * @return Диаметр графа или -1 при несвязности либо превышении предела.
     */
    int parallel_bfs(int t = -1) const {
        Mask seen(n), next(n);
        int result = 0;
        for (int first = 0; first < n; first += 64) {
            int length = std::min(n - first, 64);
            Word full = length == 64 ? ~Word{} : bit(length) - 1;
            std::fill(seen.begin(), seen.end(), 0);
            for (int i = 0; i < length; ++i)
                seen[first + i] = bit(i);
            int depth = 0;
            if (n == 1)
                return 0;
            while (true) {
                if (depth == t)
                    return -1;
                ++depth;
                // Intersect the rows to detect completion and accumulate new bits to detect a
                // stall.
                Word common = full, change = 0;
                for (int u = 0; u < n; ++u) {
                    Word mask = seen[u];
                    if (mask != full)
                        for (int v : rows[u])
                            mask |= seen[v];
                    change |= seen[u] ^ mask;
                    common &= mask;
                    next[u] = mask;
                }
                if (common == full)
                    break;
                if (!change)
                    return -1;
                seen.swap(next);
            }
            result = std::max(result, depth);
        }
        return result;
    }

    /**
     * @brief Строит замкнутые шары радиуса два вокруг всех вершин.
     *
     * @param[out] balls Битовые строки в формате adj, включающие центры шаров.
     * @pre Для результата выделен объект, отличный от adj.
     */
    void balls2(Mask& balls) const {
        balls = adj;
        for (int u = 0; u < n; ++u) {
            Word* reach = balls.data() + u * stride;
            reach[u / 64] |= bit(u);
            for (int v : rows[u]) {
                const Word* nbr = adj.data() + v * stride;
                for (int j = 0; j < stride; ++j)
                    reach[j] |= nbr[j];
            }
        }
    }

    /**
     * @brief Проверяет верхнюю границу диаметра.
     *
     * Для малых границ достаточно проверить смежность или пересечение окрестностей. Для больших
     * границ используется поиск в ширину с ограничением глубины.
     *
     * @param[in] t Предельная длина кратчайшего пути в рёбрах.
     * @return Истина, если граф связен и его диаметр не превосходит t. Для отрицательной границы
     *     возвращается ложь.
     */
    bool within(int t) const {
        if (t <= 0)
            return t == 0 && n == 1;
        if (t == 1)
            return std::all_of(rows.begin(), rows.end(),
                               [&](const auto& r) { return int(r.size()) == n - 1; });
        if (t == 2 && stride == 1) {
            Word full = n == 64 ? ~Word{} : bit(n) - 1;
            for (int u = 0; u < n; ++u) {
                Word reach = adj[u] | bit(u);
                for (int v : rows[u])
                    reach |= adj[v];
                if (reach != full)
                    return false;
            }
            return true;
        }
        if (t > 4)
            return (t > 32 ? bfs(t) : parallel_bfs(t)) >= 0;
        Mask balls;
        if (t > 2)
            balls2(balls);
        // Проверка встречи шаров. Для несмежных вершин при t=2
        // достаточно открытых окрестностей, при t=3 нужен один шар B2.
        const Mask& left = t == 4 ? balls : adj;
        const Mask& right = t == 2 ? adj : balls;
        for (int u = 0; u < n; ++u)
            for (int v = u + 1; v < n; ++v) {
                if (has(u, v))
                    continue;
                bool met = false;
                for (int j = 0; j < stride; ++j)
                    if (left[u * stride + j] & right[v * stride + j]) {
                        met = true;
                        break;
                    }
                if (!met)
                    return false;
            }
        return true;
    }

    /**
     * @brief Вычисляет точный диаметр с учётом размера и плотности графа.
     *
     * После проверки полноты графа оценка по минимальной степени может подтвердить диаметр два.
     * Для крупных графов сначала выполняется ограниченный по глубине обход группами источников.
     *
     * @return Наибольшее из кратчайших расстояний в рёбрах или -1 для несвязного графа.
     */
    int diameter() const {
        if (n == 1)
            return 0;
        if (within(1))
            return 1;
        // Минимальная степень даёт достаточный тест двух шагов даже
        // для нерегулярного графа.
        if (std::all_of(rows.begin(), rows.end(),
                        [&](const auto& r) { return 2 * int(r.size()) >= n - 1; }))
            return 2;
        if (n <= 256)
            return parallel_bfs();
        // A failed bounded pass cannot distinguish a large diameter from disconnection.
        int result = parallel_bfs(32);
        return result < 0 ? bfs() : result;
    }
};
}
