/**
 * @file exact_canon.hpp
 * @brief Проверяет добавленные рёбра и выбирает представителя класса по симметриям.
 *
 * Одно колесо допускает повороты и отражения. При нескольких колёсах перестановка
 * переносит копии целиком и сохраняет локальные номера вершин внутри каждой копии.
 */

#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

/// @brief Точный поиск, учёт симметрий и независимый подсчёт способов достроить граф.
namespace exact {
/// @brief Беззнаковое слово для масок вершин, счётчиков и кратностей.
using U = std::uint64_t;

/// @brief Индексы концов неориентированного ребра с нумерацией от нуля.
using Edge = std::pair<int, int>;

/// @brief Список рёбер, который normalize() упорядочивает лексикографически.
using Edges = std::vector<Edge>;

/**
 * @brief Проверяет обязательное условие точного алгоритма.
 * @param[in] condition Условие, которое должно выполняться.
 * @param[in] message Текст ошибки для исключения.
 * @throws std::invalid_argument Если условие ложно.
 */
inline void require(bool condition, const char* message) {
    if (!condition)
        throw std::invalid_argument(message);
}

/**
 * @brief Измеряет длину кратчайшей дуги между вершинами цикла.
 * @param[in] n Длина цикла.
 * @param[in] u Индекс первой вершины из диапазона `[0, n)`.
 * @param[in] v Индекс второй вершины из диапазона `[0, n)`.
 * @return Число рёбер на кратчайшей дуге.
 */
inline int arc(int n, int u, int v) {
    int diff = std::abs(u - v);
    return std::min(diff, n - diff);
}

/**
 * @brief Проверяет допустимость добавленных рёбер и упорядочивает их.
 *
 * Для одного колеса допустимы только хорды, для нескольких — только рёбра между
 * разными колёсами. Перед сортировкой списка меньший индекс ставится первым в паре.
 *
 * @param[in] n Число вершин в колесе, не менее четырёх.
 * @param[in] w Положительное число колёс. Общее число вершин не превышает 4096.
 * @param[in,out] edges Пары вершин. Список может измениться даже при ошибке проверки.
 * @throws std::invalid_argument При недопустимых размерах, индексах вершин, петлях,
 *                               повторах рёбер или неверном типе ребра.
 */
inline void normalize(int n, int w, Edges& edges) {
    require(n >= 4 && n <= 4096 && w >= 1 && w <= 4096 / n, "Нужны N ≥ 4, W ≥ 1 и NW ≤ 4096");
    for (auto& [u, v] : edges) {
        if (u > v)
            std::swap(u, v);
        require(0 <= u && u < v && v < n * w, "Петля или индекс вершины вне диапазона");
        require(w == 1 ? arc(n, u, v) > 1 : u / n != v / n, "Недопустимый тип добавленного ребра");
    }
    std::sort(edges.begin(), edges.end());
    require(std::adjacent_find(edges.begin(), edges.end()) == edges.end(), "Повтор ребра");
}

/**
 * @brief Вычисляет порядок группы перестановок колёс.
 * @param[in] n Число колёс от 0 до 20 для точного результата в 64 битах.
 * @return Факториал @p n в беззнаковой арифметике.
 */
inline U factorial(int n) {
    U f = 1;
    for (int i = 2; i <= n; ++i)
        f *= i;
    return f;
}

/**
 * @brief Хранит канонический список рёбер и кратность его минимума.
 *
 * При точном подсчёте число преобразований, дающих минимальный образ, равно порядку
 * стабилизатора исходного набора рёбер. Для более чем 20 колёс общий алгоритм
 * пропускает множители кратности при объединении равнозначных ветвей.
 */
struct Canon {
    Edges edges;      ///< Лексикографически наименьший список добавленных рёбер.
    U stabilizer = 0; ///< Кратность выбранного образа с учётом ограничения на число колёс.
};

// Лексикографически сравниваем списки соседей. Если один является началом
// другого, первым идёт ДЛИННЫЙ список (включённое ребро кодируется нулём).
/**
 * @brief Сравнивает строки смежности, отдавая приоритет ребру в первой различной позиции.
 *
 * @param[in] a Первый отсортированный список соседей или элементов блока.
 * @param[in] b Второй список в том же представлении.
 * @return -1, если первым идёт @p a, 1, если первым идёт @p b, или 0 при равенстве.
 *         Если один список служит началом другого, более длинный идёт первым.
 */
inline int compare_row(const std::vector<int>& a, const std::vector<int>& b) {
    const auto [i, j] = std::mismatch(a.begin(), a.end(), b.begin(), b.end());
    if (i == a.end())
        return j == b.end() ? 0 : 1;
    if (j == b.end())
        return -1;
    return *i < *j ? -1 : 1;
}

/// Лента циклических смещений. Разделитель равен n и больше любого смещения.
using Offsets = std::vector<std::uint16_t>;

/**
 * @brief Находит начало минимального циклического сдвига и его кратность.
 *
 * При первом несовпадении после k равных символов проигрывают также k следующих
 * начал со сдвинутым на столько же конкурентом. Если два оставшихся сдвига
 * равны, расстояние между их началами даёт наименьший период.
 * @param[in] word Непустая лента.
 * @return Позиция минимума и число равных ему сдвигов.
 */
inline std::pair<int, int> least_rotation(const Offsets& word) {
    const int size = int(word.size());
    int i = 0, j = 1, k = 0;
    while (j < size && i < size && k < size) {
        auto a = word[(i + k) % size], b = word[(j + k) % size];
        if (a == b) {
            ++k;
            continue;
        }
        int& loser = a > b ? i : j;
        loser += k + 1;
        if (i == j)
            ++loser;
        k = 0;
    }
    return {std::min(i, j), k == size ? size / std::abs(i - j) : 1};
}

/**
 * @brief Ищет минимальный список хорд при поворотах и отражениях одного колеса.
 *
 * После нормализации время и память линейны по сумме порядка и числа хорд.
 * Лента состоит из строк направленных смещений соседей по циклу. Для первой
 * различной строки соседи с меньшими номерами уже определены предыдущими
 * строками. Смещения к ним больше всех смещений к ещё не пройденным вершинам.
 * Поэтому порядок лент совпадает с порядком списков рёбер. См. docs/dihedral.md.
 * @param[in] n Число вершин цикла.
 * @param[in] edges Нормализованные хорды цикла.
 * @return Минимальный набор хорд и число преобразований, дающих этот минимум.
 */
inline Canon dihedral(int n, const Edges& edges) {
    if (edges.empty())
        return {{}, U(2 * n)};
    std::vector<int> pos(n, 1);
    for (auto [u, v] : edges) {
        ++pos[u];
        ++pos[v];
    }
    int size = 0;
    for (auto& count : pos) {
        int next = size + count;
        count = size;
        size = next;
    }
    // Два прохода по отсортированным рёбрам дают возрастание смещений в строках.
    Offsets forward(size, std::uint16_t(n));
    for (auto [u, v] : edges)
        forward[pos[u]++] = std::uint16_t(v - u);
    for (auto [u, v] : edges)
        forward[pos[v]++] = std::uint16_t(n + u - v);
    Offsets backward;
    backward.reserve(size);
    for (auto it = forward.rbegin(); it != forward.rend(); ++it)
        backward.push_back(std::uint16_t(*it == n ? n : n - *it));
    auto [a, ca] = least_rotation(forward);
    auto [b, cb] = least_rotation(backward);
    std::rotate(forward.begin(), forward.begin() + a, forward.end());
    std::rotate(backward.begin(), backward.begin() + b, backward.end());
    const int cmp = forward < backward ? -1 : backward < forward ? 1 : 0;
    Canon out{{}, U(cmp < 0 ? ca : cmp > 0 ? cb : ca + cb)};
    out.edges.reserve(edges.size());
    int i = 0;
    for (int delta : cmp <= 0 ? forward : backward) {
        if (delta == n)
            ++i;
        else if (i + delta < n)
            out.edges.emplace_back(i, i + delta);
    }
    return out;
}

// Только связное паросочетание. Пустой результат означает, что требуется
// общий алгоритм (в том числе если сжатый граф имеет несколько компонент).
/**
 * @brief Ищет каноническую нумерацию для совершенного паросочетания между колёсами.
 *
 * Каждое колесо по очереди выбирается начальным. При первом переходе на новое
 * колесо ему присваивается следующий свободный номер. Если после стягивания каждого
 * колеса в вершину граф связен, так определяется порядок всех колёс.
 *
 * @param[in] n Число вершин в каждом колесе.
 * @param[in] w Число колёс, больше одного.
 * @param[in] edges Нормализованные внешние рёбра.
 * @return Минимальное паросочетание и его кратность либо пустой результат с нулевой
 *         кратностью, если нет совершенного паросочетания или стянутый граф несвязен.
 */
inline Canon matching_canon(int n, int w, const Edges& edges) {
    if (2 * int(edges.size()) != n * w)
        return {};
    std::vector<int> mate(n * w, -1), order(w), rank(w);
    for (auto [u, v] : edges) {
        if (mate[u] != -1 || mate[v] != -1)
            return {};
        mate[u] = v;
        mate[v] = u;
    }
    Canon best;
    for (int root = 0; root < w; ++root) {
        std::fill(rank.begin(), rank.end(), -1);
        order[0] = root;
        rank[root] = 0;
        int seen = 1;
        Edges image;
        image.reserve(edges.size());
        for (int u = 0; u < n * w; ++u) {
            if (u / n >= seen)
                return {};
            int v = mate[order[u / n] * n + u % n];
            if (rank[v / n] < 0) {
                rank[v / n] = seen;
                order[seen++] = v / n;
            }
            int j = rank[v / n] * n + v % n;
            if (u < j)
                image.emplace_back(u, j);
        }
        if (!best.stabilizer || image < best.edges)
            best = {std::move(image), 1};
        else if (image == best.edges)
            ++best.stabilizer;
    }
    return best;
}

// У каждого уже назначенного колеса все блоки, ведущие в одну и ту же
// группу ещё не назначенных колёс, равны. Новая строка блоков уточняет
// группы. Внутри группы меньший блок обязан предшествовать большему.
/**
 * @brief Ищет минимум по перестановкам колёс последовательным уточнением разбиения.
 *
 * На каждом шаге фиксируется одно колесо. Остальные остаются в общей группе, пока
 * их связи со всеми зафиксированными колёсами совпадают. Взаимозаменяемые кандидаты
 * представлены одной ветвью. Объект хранит блоки связей и результаты проверок
 * взаимозаменяемости для одного запуска run().
 */
class WheelCanon {
    int n,                                ///< Число вершин в колесе.
        w;                                ///< Число колёс.
    std::vector<std::vector<int>> blocks; ///< Локальные пары в виде `строка * n + столбец`.
    std::vector<signed char> twins;       ///< Результаты обменов колёс, -1 до проверки.
    std::vector<int> best; ///< Исходный индекс колеса на каждой позиции лучшего порядка.
    U multiplicity = 0;    ///< Суммарный вес перестановок с минимальным образом.

    /**
     * @brief Даёт доступ к связям от одного колеса к другому.
     * @param[in] a Индекс исходного колеса.
     * @param[in] b Индекс целевого колеса.
     * @return Ссылка на отсортированный блок, принадлежащий объекту.
     */
    const auto& block(int a, int b) const {
        return blocks[a * w + b];
    }

    /**
     * @brief Проверяет и запоминает, сохраняет ли обмен двух колёс все связи.
     * @param[in] a Индекс первого колеса.
     * @param[in] b Индекс второго колеса.
     * @return Истина, если при обмене сохраняются взаимные связи и связи с остальными.
     */
    bool interchangeable(int a, int b) {
        auto& cached = twins[a * w + b];
        if (cached < 0) {
            cached = block(a, b) == block(b, a);
            for (int c = 0; cached && c < w; ++c)
                if (c != a && c != b && block(a, c) != block(b, c))
                    cached = 0;
            twins[b * w + a] = cached;
        }
        return cached;
    }

    // Сравниваем только назначенные строки. В них порядок неразличимых
    // столбцов не влияет на результат. Ищем самую раннюю разную пару.
    /**
     * @brief Сравнивает уже назначенные строки текущего порядка с лучшим порядком.
     * @param[in] p Индексы колёс в предлагаемом порядке.
     * @param[in] depth Число зафиксированных колёс.
     * @return -1 для меньшего префикса, 1 для большего и 0 при равенстве.
     */
    int prefix(const std::vector<int>& p, int depth) const {
        for (int i = 0; i < depth; ++i) {
            int row = n, cmp = 0;
            for (int j = i + 1; j < w && row != 0; ++j) {
                auto &a = block(p[i], p[j]), &b = block(best[i], best[j]);
                if (&a == &b)
                    continue;
                auto [x, y] = std::mismatch(a.begin(), a.end(), b.begin(), b.end());
                // The sentinel sorts after every valid local pair.
                int u = x == a.end() ? n * n : *x, v = y == b.end() ? n * n : *y;
                int r = std::min(u, v) / n;
                // An earlier local row wins even if its block is farther to the right.
                if (r < row) {
                    row = r;
                    cmp = u < v ? -1 : 1;
                }
            }
            if (cmp)
                return cmp;
        }
        return 0;
    }

    /**
     * @brief Продолжает перестановку и обновляет наименьший образ и его кратность.
     *
     * В первой группе выбирается один представитель каждого набора взаимозаменяемых
     * колёс. Связи от выбранного колеса уточняют порядок и границы оставшихся групп.
     * Префикс, превышающий лучший, исключает совпадение с минимумом и улучшение.
     *
     * @param[in] p Текущий порядок колёс.
     * @param[in] ends Индексы сразу за концами оставшихся групп в @p p.
     * @param[in] pos Первая незаполненная позиция.
     * @param[in] weight Число эквивалентных вариантов, объединённых в текущей ветви.
     *                    Если колёс больше 20, используется единичный вес.
     */
    void visit(const std::vector<int>& p, const std::vector<int>& ends, int pos, U weight) {
        if (pos == w) {
            int cmp = prefix(p, w);
            if (cmp < 0) {
                best = p;
                multiplicity = weight;
            } else if (!cmp)
                multiplicity += weight;
            return;
        }
        std::vector<int> heads, count;
        for (int i = pos; i < ends.front(); ++i) {
            int t = 0;
            while (t < int(heads.size()) && !interchangeable(p[heads[t]], p[i]))
                ++t;
            if (t == int(heads.size())) {
                heads.push_back(i);
                count.push_back(1);
            } else
                ++count[t];
        }
        for (int t = 0; t < int(heads.size()); ++t) {
            auto next = p;
            std::swap(next[pos], next[heads[t]]);
            int a = next[pos], first = pos + 1;
            std::vector<int> split;
            for (int last : ends) {
                if (last <= first)
                    continue;
                std::sort(next.begin() + first, next.begin() + last,
                          [&](int b, int c) { return compare_row(block(a, b), block(a, c)) < 0; });
                for (int i = first + 1; i < last; ++i)
                    if (block(a, next[i - 1]) != block(a, next[i]))
                        split.push_back(i);
                split.push_back(last);
                first = last;
            }
            if (prefix(next, pos + 1) <= 0)
                visit(next, split, pos + 1, w <= 20 ? weight * count[t] : 1);
        }
    }

public:
    /**
     * @brief Строит блоки связей в обоих направлениях по исходным рёбрам.
     * @param[in] n Число вершин в каждом колесе.
     * @param[in] w Число колёс.
     * @param[in] edges Нормализованные внешние рёбра. Ссылка на них не сохраняется.
     */
    WheelCanon(int n, int w, const Edges& edges)
        : n(n), w(w), blocks(w * w), twins(w * w, -1), best(w) {
        for (auto [u, v] : edges) {
            blocks[(u / n) * w + v / n].push_back((u % n) * n + v % n);
            blocks[(v / n) * w + u / n].push_back((v % n) * n + u % n);
        }
        for (auto& b : blocks)
            std::sort(b.begin(), b.end());
    }

    /**
     * @brief Ищет лучший порядок колёс и переводит в него исходные рёбра.
     * @param[in] edges Тот же нормализованный набор рёбер, что и при создании объекта.
     * @pre Используется новый объект с нулевым начальным значением кратности.
     * @return Минимальный список рёбер и его кратность при числе колёс до 20 включительно.
     *         При большем числе колёс следует использовать только список рёбер.
     */
    Canon run(const Edges& edges) {
        std::iota(best.begin(), best.end(), 0);
        auto p = best;
        visit(p, {w}, 0, 1);
        // Invert the chosen order to map old wheel indices to new labels.
        for (int i = 0; i < w; ++i)
            p[best[i]] = i;
        Edges image;
        image.reserve(edges.size());
        for (auto [u, v] : edges) {
            int a = p[u / n] * n + u % n, b = p[v / n] * n + v % n;
            image.emplace_back(std::min(a, b), std::max(a, b));
        }
        std::sort(image.begin(), image.end());
        return {std::move(image), multiplicity};
    }
};

/**
 * @brief Выбирает канонический образ нормализованного набора рёбер.
 *
 * Для одного колеса используются повороты и отражения. Для нескольких колёс сначала
 * проверяется применимость алгоритма для связного паросочетания. В остальных случаях
 * сравниваются оба порядка двух колёс либо уточняются группы большего набора колёс.
 *
 * @param[in] n Число вершин в каждом колесе.
 * @param[in] w Число колёс.
 * @param[in] sorted Проверенные рёбра в порядке, который задаёт normalize().
 * @return Лексикографически наименьший список рёбер при допустимых симметриях.
 *         Поле стабилизатора пригодно для подсчёта орбит при числе колёс до 20.
 */
inline Canon canonical(int n, int w, const Edges& sorted) {
    if (w == 1)
        return dihedral(n, sorted);
    if (auto c = matching_canon(n, w, sorted); c.stabilizer)
        return c;
    if (w == 2) {
        Edges image;
        image.reserve(sorted.size());
        for (auto [u, v] : sorted)
            image.emplace_back(v - n, u + n);
        std::sort(image.begin(), image.end());
        if (image < sorted)
            return {std::move(image), 1};
        return {sorted, 1 + U(image == sorted)};
    }
    return WheelCanon(n, w, sorted).run(sorted);
}
} // namespace exact
