/**
 * @file search_start.hpp
 * @brief Построение начальных хорд колеса и межколёсных рёбер.
 *
 * В каждом слое повторяется один регулярный граф с выделенным гамильтоновым циклом. Вершина на
 * позиции i в слое a имеет общий номер a * n + i.
 */

#pragma once
#include "search_graph.hpp"
#include "cubic_start.hpp"
#include "double_start.hpp"

namespace gre::search {
/**
 * @brief Генератор SplitMix64 для одной траектории поиска.
 *
 * Все операции выборки используют общую последовательность, состояние которой сохраняется в
 * контрольной точке.
 */
struct Random {
    /// Начальное значение до первой выборки и текущее состояние генератора после неё.
    Word state;
    // SplitMix64. Порядок выборок не зависит от реализации std::shuffle.
    /**
     * @brief Переходит к следующему состоянию генератора.
     *
     * @return Очередное 64-разрядное число после перемешивания битов.
     */
    Word next() {
        Word x = (state += 0x9e3779b97f4a7c15ULL);
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    /**
     * @brief Берёт остаток от деления очередного числа на заданную границу.
     *
     * @param[in] bound Положительная верхняя граница, не включаемая в диапазон.
     * @return Целое число от нуля до bound минус один.
     */
    int pick(int bound) {
        return int(next() % Word(bound));
    }

    /**
     * @brief Масштабирует старшие 53 бита для проверки вероятности принятия хода.
     *
     * @return Число от нуля включительно до единицы не включительно.
     */
    double uniform() {
        return double(next() >> 11) * 0x1.0p-53;
    }

    /**
     * @brief Перемешивает элементы алгоритмом Фишера — Йетса с конца массива.
     *
     * @param[in,out] v Последовательность целых чисел для перестановки на месте.
     */
    void shuffle(std::vector<int>& v) {
        for (int i = int(v.size()); i > 1; --i)
            std::swap(v[i - 1], v[pick(i)]);
    }
};

/**
 * @brief Параметры колеса, внешних связей и стратегии поиска.
 *
 * На каждую вершину приходится два ребра выделенного цикла и k - 2 хорды. В цилиндре к ним
 * добавляются l рёбер в другие слои.
 */
struct Problem {
    int n,              ///< Число вершин в одном колесе.
        k,              ///< Степень вершины внутри колеса с учётом двух рёбер цикла.
        w,              ///< Число слоёв.
        l,              ///< Число соседей каждой вершины в других слоях.
        cap,            ///< Предел диаметра колеса при совместном поиске. Ноль снимает ограничение.
        target;         ///< Целевой диаметр всего графа. Ноль отключает остановку по цели.
    bool joint = false, ///< Разрешает менять хорды во всех слоях цилиндра одновременно.
        incremental = true;     ///< Запрашивает локальный пересчёт при пороге два.
    std::string start = "auto", ///< Способ построения начального графа.
        method = "anneal";      ///< Правило принятия предложенных ходов.

    /**
     * @brief Считает вершины во всех слоях.
     *
     * @return Произведение порядка колеса на число слоёв.
     */
    int size() const {
        return n * w;
    }

    /**
     * @brief Проверяет степени, чётность сумм степеней, порядок графа и параметры поиска.
     *
     * Дополнительные условия отдельных построений, например ограничения two_rows(), проверяются
     * при их вызове.
     *
     * @throws std::invalid_argument При недопустимых размерах, степенях, порогах, режиме
     *     совместного поиска или названиях методов.
     */
    void validate() const {
        check(n >= 4 && n <= max_order && 3 <= k && k < n && (n * k) % 2 == 0,
              "Недопустимые параметры колеса");
        check(w >= 1 && w <= max_order / n, "Требуется 1 ≤ NW ≤ 4096");
        check(w == 1 ? l == 0 : (1 <= l && l <= n * (w - 1) && (size() * l) % 2 == 0),
              "Недопустимая внешняя квота");
        check(cap >= 0 && target >= 0, "Отрицательный порог");
        check(!joint || w > 1, "Совместный поиск задан без цилиндра");
        check(method == "anneal" || method == "local" || method == "tabu" || method == "random",
              "Неизвестный метод поиска");
        check(start == "auto" || start == "random" || start == "cyclic" || start == "affine" ||
                  start == "shift" || start == "two_rows" || start == "permutation",
              "Неизвестный способ построения графа");
    }
};

/**
 * @brief Проверяет принадлежность ребра выделенному циклу с учётом замыкания.
 *
 * @param[in] n Длина цикла.
 * @param[in] u Первая позиция.
 * @param[in] v Вторая позиция.
 * @return Истина, если позиции соседствуют по модулю n.
 */
inline bool cycle(int n, int u, int v) {
    return (u + 1) % n == v || (v + 1) % n == u;
}

/**
 * @brief Извлекает хорды одного колеса.
 *
 * @param[in] h Колесо с нумерацией вдоль цикла.
 * @return Все рёбра вне цикла по одному разу, меньший индекс в каждой паре стоит первым.
 */
inline Edges wheel_edges(const Graph& h) {
    Edges out;
    for (int u = 0; u < h.n; ++u)
        for (int v : h.rows[u])
            if (u < v && !cycle(h.n, u, v))
                out.emplace_back(u, v);
    return out;
}

/**
 * @brief Извлекает рёбра между разными слоями.
 *
 * @param[in] g Граф с последовательной нумерацией вершин по слоям.
 * @param[in] n Положительное число вершин в одном слое.
 * @return Межколёсные рёбра от слоя с меньшим номером к слою с большим номером.
 */
inline Edges external_edges(const Graph& g, int n) {
    Edges out;
    for (int u = 0; u < g.n; ++u)
        for (int v : g.rows[u])
            if (u / n < v / n)
                out.emplace_back(u, v);
    return out;
}

/**
 * @brief Строит колесо из двух циклических рядов, связанных набором сдвигов.
 *
 * Массив position задаёт порядок вершин на выбранном гамильтоновом цикле. После исключения рёбер
 * этого цикла остаются хорды для make_wheel(), включая два ребра, по которым разомкнули
 * ряды. Построение цикла и доказательство диаметра два приведены в `docs/bounds.md`, раздел 4.4.
 *
 * @param[in] n Порядок колеса, равный 4 * k + 6.
 * @param[in] k Требуемая степень колеса, не меньше восьми.
 * @return Хорды в нумерации выделенного цикла.
 * @throws std::invalid_argument При неподдерживаемых размерах или недопустимом ребре.
 */
inline Edges two_rows(int n, int k) {
    check(n == 4 * k + 6 && k >= 8, "Два ряда требуют N=4K+6 и K≥8");
    int q = n / 2, h = k + 1;
    const bool small = k <= 9;
    int a = small ? 5 : h, b = small ? 4 : h;
    std::vector<int> position(n), shifts;
    for (int i = 0; i < q; ++i) {
        position[(q - i) * a % q] = i;
        position[q + ((small ? 1 : 0) + (i + 1) * b) % q] = q + i;
    }
    if (small) {
        shifts = {0, 1, 3, 7};
        if (k == 9)
            shifts.push_back(10);
    } else {
        for (int s = 0; s <= k - 6; ++s)
            shifts.push_back(s);
        shifts.push_back(h);
    }
    Graph wheel(n, k);
    auto add = [&](int u, int v) { wheel.add(position[u], position[v]); };
    for (int i = 0; i < q; ++i) {
        for (int step : {a, small ? 8 : 6})
            add(i, (i + step) % q);
        for (int step : {b, small ? 9 : 6})
            add(q + i, q + (i + step) % q);
        for (int s : shifts)
            add(i, q + (i + s) % q);
    }
    return wheel_edges(wheel);
}

/**
 * @brief Подбирает хорды, дополняющие цикл до заданной степени.
 *
 * Автоматический режим может выбрать два ряда или сравнивать наборы циклических шагов по диаметру
 * и числу наиболее удалённых вершин. Для степени три дополнительно проверяются паросочетания с
 * нечётными сдвигами.
 *
 * @param[in] p Проверенные параметры задачи и способ построения старта.
 * @param[in,out] rng Генератор для перестановок шагов и обмена концами хорд.
 * @param[in] mix Перемешать начальные шаги и попробовать обмены с сохранением степеней.
 * @return Хорды одного слоя без рёбер выделенного цикла.
 * @throws std::invalid_argument Если запрошенная двухрядная конструкция неприменима.
 */
inline Edges construct_chords(const Problem& p, Random& rng, bool mix) {
    const int n = p.n, k = p.k;
    if (!mix && p.start == "auto" && k == 3) {
        auto chords = cubic_start(n);
        if (!chords.empty())
            return chords;
    }
    if (!mix && (p.start == "two_rows" || (p.start == "auto" && n == 4 * k + 6 && k >= 8)))
        return two_rows(n, k);
    if (!mix && p.start == "auto" && k == 4) {
        // Свидетели SAT для крайних порядков перед запретом Эрдёша–Файтловича–Хоффмана.
        if (n == 14)
            return {{0, 7},  {0, 10}, {1, 5},  {1, 12}, {2, 9}, {2, 13}, {3, 7},
                    {3, 11}, {4, 8},  {4, 10}, {5, 13}, {6, 9}, {6, 11}, {8, 12}};
        if (n == 15)
            return {{0, 4},  {0, 6}, {1, 9},  {1, 11}, {2, 7},  {2, 13}, {3, 7},  {3, 10},
                    {4, 12}, {5, 9}, {5, 13}, {6, 11}, {8, 12}, {8, 14}, {10, 14}};
    }
    if (!mix && p.start == "auto" && n == 12 && k == 4) {
        // Циркулянт с шагами ±2, ±3 в нумерации по гамильтонову циклу, § 9.
        constexpr int order[] = {0, 2, 4, 6, 8, 10, 1, 11, 9, 7, 5, 3};
        int position[12];
        for (int i = 0; i < n; ++i)
            position[order[i]] = i;
        Graph wheel(n, k);
        for (int i = 0; i < n; ++i)
            for (int step : {2, 3})
                wheel.add(position[i], position[(i + step) % n]);
        return wheel_edges(wheel);
    }
    if (!mix && p.start == "auto" && n >= 6 && n % 2 == 0 && k == n - 3) {
        // Дополнение — один чётный цикл. Соединяем обходы чётных и нечётных
        // номеров двумя рёбрами длины три, не затрагивая выделенный цикл.
        std::vector<int> next(n);
        for (int i = 0; i < n; ++i)
            next[i] = (i + (i % 2 ? n - 2 : 2)) % n;
        next[n - 2] = n - 5;
        next[n - 3] = 0;
        Edges result;
        result.reserve(n * (k - 2) / 2);
        for (int i = 0; i < n; ++i)
            for (int j = i + 2; j < n; ++j)
                if (!cycle(n, i, j) && next[i] != j && next[j] != i)
                    result.emplace_back(i, j);
        return result;
    }
    std::vector<int> steps;
    for (int i = 2; 2 * i < n; ++i)
        steps.push_back(i);
    if (mix)
        rng.shuffle(steps);
    if (!mix && p.start == "auto" && n == 2 * k + 3) {
        // K = 2m. Шаги ±1, …, ±(m−1), ±(m+1) дают диаметр два при N = 4m+3.
        // В списке хорд, начинающемся с двойки, заменяем последний шаг m на m+1.
        std::swap(steps[k / 2 - 2], steps[k / 2 - 1]);
    } else if (!mix && p.start == "auto" && n >= 20 && n % 4 == 0 && n == 2 * k + 4) {
        // N = 4m. Шаги ±1, …, ±(m−2), ±(m+2) покрывают все расстояния за два шага.
        std::swap(steps[n / 4 - 3], steps[n / 4]);
    } else if (!mix && p.start == "auto" && k >= 4 && k < n - 1) {
        // В циркулянте сложение шагов коммутативно. Даже с антиподом за
        // два шага достижимо не более ceil((k+1)²/2) вершин. Выше границы
        // сначала проверяем нециклические конструкции. Новый выбор касается
        // только начального P, фиксированные основания и рестарты не меняем.
        const bool beyond = n > ((k + 1) * (k + 1) + 1) / 2;
        if (p.w == 1 && beyond) {
            if (auto chords = double_start::construct(n, k); !chords.empty())
                return chords;
        }
        // Для циркулянта достаточно одного источника. Переберём все
        // одношаговые варианты и ограниченное число остальных.
        const int use = (k - 2) / 2;
        const int tries = use == 1 ? int(steps.size()) : std::min(32, 4000000 / (n * k) + 1);
        std::vector<int> candidate = steps, dist(n), queue(n);
        std::pair<int, int> best{n, n};
        for (int j = 0; j < tries; ++j) {
            if (use == 1)
                std::swap(candidate[0], candidate[j]);
            else if (j)
                rng.shuffle(candidate);
            std::fill(dist.begin(), dist.end(), -1);
            dist[0] = 0;
            queue[0] = 0;
            int end = 1;
            for (int i = 0; i < end && end < n; ++i) {
                int u = queue[i];
                auto push = [&](int x) {
                    if (dist[x] == -1) {
                        dist[x] = dist[u] + 1;
                        queue[end++] = x;
                    }
                };
                push((u + 1) % n);
                push((u + n - 1) % n);
                if (k % 2)
                    push((u + n / 2) % n);
                for (int m = 0; m < use; ++m) {
                    push((u + candidate[m]) % n);
                    push((u + n - candidate[m]) % n);
                }
            }
            // Rotations preserve distances, so the last BFS layer from zero suffices to break
            // ties.
            int d = dist[queue[n - 1]];
            std::pair<int, int> score{d, int(std::count(dist.begin(), dist.end(), d))};
            if (score < best) {
                best = score;
                steps = candidate;
            }
            if (d == 2)
                break;
        }
        if (p.w == 1 && k == 4 && best.first > 3 && 24 <= n && n <= 34) {
            // Два гамильтоновых цикла. Удаление последней метки и соединение
            // её соседей в каждом цикле сохраняет диаметр три на всём отрезке
            // 24…34. Для каждого n отсутствие общих рёбер и все расстояния
            // проверяются в test_start_quality.py. Нижняя оценка 3 из n>4²+1.
            constexpr int outer[] = {0,  27, 1,  2,  25, 33, 24, 26, 3,  32, 4,  5,
                                     6,  31, 7,  8,  9,  29, 10, 28, 11, 12, 13, 14,
                                     30, 15, 16, 17, 18, 19, 20, 21, 22, 23};
            constexpr int inner[] = {0,  8,  12, 17, 4,  23, 24, 7,  20, 10, 5, 13,
                                     33, 2,  19, 32, 27, 6,  15, 21, 11, 3,  1, 9,
                                     16, 25, 22, 28, 31, 18, 30, 26, 29, 14};
            int pos[34], index = 0;
            for (int x : outer)
                if (x < n)
                    pos[x] = index++;
            Edges chords;
            int previous = inner[33];
            for (int x : inner)
                if (x < n) {
                    chords.push_back(edge(pos[previous], pos[x]));
                    previous = x;
                }
            return chords;
        }
        // Запасной циркулянт. Интервалы радиуса a покрывают смещения
        // до половины окружности. При нечётном K помогает антипод.
        const int half = k / 2, a = (half + k % 2) / 2, b = half - a, width = 2 * a + 1;
        if (best.first > 2 && n <= width * (2 * b + 1 + k % 2)) {
            std::vector<bool> used(n / 2 + 1);
            steps.clear();
            auto add = [&](int s) {
                if (s > 1 && !used[s]) {
                    used[s] = true;
                    steps.push_back(s);
                }
            };
            for (int s = 2; s <= a; ++s)
                add(s);
            for (int j = 1; j <= b; ++j)
                add(std::min(j * width, (n - 1) / 2));
            for (int s = 2; int(steps.size()) < use && 2 * s < n; ++s)
                add(s);
            check(int(steps.size()) == use, "Недостаточно шагов циркулянта");
        } else if (p.w == 1 && !beyond && best.first > 2) {
            if (auto chords = double_start::construct(n, k); !chords.empty())
                return chords;
        }
    }

    Edges result;
    for (int j = 0; j < (k - 2) / 2; ++j)
        for (int i = 0; i < n; ++i)
            result.push_back(edge(i, (i + steps[j]) % n));
    if (k % 2) {
        if (!mix && n >= 6 && k == 3 && p.start == "auto") {
            int best_step = n / 2, best_d = n / 4 + 1;
            std::vector<int> d(n), queue(n);
            for (int step = 3; step < n - 1; step += 2) {
                // Отражение i -> 1-i меняет чётность, поворот на два
                // транзитивен внутри каждого класса чётности.
                std::fill(d.begin(), d.end(), -1);
                d[0] = 0;
                queue[0] = 0;
                int end = 1;
                for (int t = 0; t < end && end < n; ++t) {
                    int u = queue[t], add = u % 2 ? n - step : step;
                    for (int v : {(u + 1) % n, (u + n - 1) % n, (u + add) % n})
                        if (d[v] == -1) {
                            d[v] = d[u] + 1;
                            queue[end++] = v;
                        }
                }
                if (d[queue[n - 1]] < best_d) {
                    best_d = d[queue[n - 1]];
                    best_step = step;
                }
            }
            if (best_step == n / 2)
                for (int i = 0; i < n / 2; ++i)
                    result.emplace_back(i, i + n / 2);
            else
                for (int i = 0; i < n; i += 2)
                    result.push_back(edge(i, (i + best_step) % n));
        } else {
            for (int i = 0; i < n / 2; ++i)
                result.emplace_back(i, i + n / 2);
        }
    }
    // Switch two chords only when both replacement edges are new and outside the cycle.
    if (mix && k < n - 1) {
        Graph used(n, result);
        const int count = int(result.size());
        for (int t = 0; t < 4 * count; ++t) {
            int i = rng.pick(count), j = rng.pick(count);
            auto [u, v] = result[i];
            auto [x, y] = result[j];
            if (rng.pick(2))
                std::swap(x, y);
            if (u == x || v == y || cycle(n, u, x) || cycle(n, v, y) || used.has(u, x) ||
                used.has(v, y))
                continue;
            used.erase(u, v);
            used.erase(x, y);
            used.add(u, x);
            used.add(v, y);
            result[i] = edge(u, x);
            result[j] = edge(v, y);
        }
    }
    return result;
}

/**
 * @brief Дополняет хорды гамильтоновым циклом и проверяет полученное колесо.
 *
 * @param[in] p Проверенные параметры, задающие порядок и степень колеса.
 * @param[in] chords Хорды в локальной нумерации колеса.
 * @return Регулярный граф из цикла и хорд.
 * @throws std::invalid_argument При неверном числе хорд, недопустимом ребре или нарушении степени.
 */
inline Graph make_wheel(const Problem& p, const Edges& chords) {
    Graph h(p.n, p.k);
    check(int(chords.size()) == p.n * (p.k - 2) / 2, "Неверное количество хорд");
    for (int i = 0; i < p.n; ++i)
        h.add(i, (i + 1) % p.n);
    for (auto [x, y] : chords)
        h.add(x, y);
    h.quota(p.k);
    return h;
}

/**
 * @brief Строит начальные рёбра между слоями.
 *
 * Для двух слоёв используются сдвиги с возможным аффинным множителем. Для ряда трёхслойных
 * конфигураций и внешней степени один предусмотрены отдельные схемы. Общая конструкция использует
 * циклические шаги в нумерации с чередованием слоёв.
 *
 * @param[in] p Проверенные параметры задачи с числом слоёв и внешней степенью.
 * @param[in,out] rng Генератор для перестановок меток внутри слоёв.
 * @param[in] mix Переставить метки в каждом слое независимо от выбранного способа старта.
 * @return Межколёсные рёбра в общей нумерации или пустой список для одного колеса.
 */
inline Edges construct_external(const Problem& p, Random& rng, bool mix) {
    const int n = p.n, w = p.w, l = p.l, size = p.size();
    Edges out;
    if (w == 1)
        return out;
    out.reserve(size * l / 2);
    if (w == 2) {
        int mul = (p.start == "affine" && n % 2) ? 2 : 1;
        for (int i = 0; i < n; ++i)
            for (int s = 0; s < l; ++s)
                out.emplace_back(i, n + (mul * i + s) % n);
    } else if (w == 3 && (l == 2 || l == 3 || l == 4)) {
        for (int a = 0; a < 3; ++a)
            for (int i = 0; i < n; ++i) {
                int b = (a + 1) % 3;
                out.emplace_back(a * n + i, b * n + i);
                if (l == 4 || (l == 3 && i % 2 == 0))
                    out.emplace_back(a * n + i, b * n + (i + 1) % n);
            }
    } else if (!mix && p.start == "auto" && w == 4 && l == 3 && n == 2 * p.k + 3) {
        // Четыре копии каждого номера образуют K4. В нужный слой достаточно одного шага.
        for (int a = 0; a < w; ++a)
            for (int b = a + 1; b < w; ++b)
                for (int i = 0; i < n; ++i)
                    out.emplace_back(a * n + i, b * n + i);
    } else if (l == 1) {
        // При чётном W чередуем два паросочетания колёс, при
        // нечётном W свой чётный номер соединяем с нечётным в следующем.
        if (w % 2 == 0) {
            for (int i = 0; i < n; ++i)
                for (int a = i % 2; a < w; a += 2)
                    out.emplace_back(a * n + i, ((a + 1) % w) * n + i);
        } else {
            for (int i = 0; i < n; i += 2)
                for (int a = 0; a < w; ++a)
                    out.emplace_back(a * n + i, ((a + 1) % w) * n + i + 1);
        }
    } else {
        // Циклические шаги по x=a+Wi. При нечётном L и чётном N
        // используем половину шага 1. Связность дают шаги 1 либо
        // 2 вместе с паросочетанием между соседними колёсами.
        auto index = [&](int x) { return x % w * n + (x % size) / w; };
        int first = 1;
        if (l % 2) {
            if (n % 2) {
                for (int x = 0; x < size / 2; ++x)
                    out.emplace_back(index(x), index(x + size / 2));
            } else {
                for (int x = 0; x < size; x += 2)
                    out.emplace_back(index(x), index(x + 1));
                first = 2;
            }
        }
        // A step divisible by the layer count would join two vertices of the same wheel.
        for (int s = first, left = l / 2; left; ++s)
            if (s % w != 0) {
                for (int x = 0; x < size; ++x)
                    out.emplace_back(index(x), index(x + s));
                --left;
            }
    }
    if (mix || p.start == "permutation") {
        // Independent permutations keep the external degree and the layer pairs unchanged.
        std::vector<int> label(size);
        std::iota(label.begin(), label.end(), 0);
        for (int a = 0; a < w; ++a)
            for (int i = n; i > 1; --i)
                std::swap(label[a * n + i - 1], label[a * n + rng.pick(i)]);
        for (auto& [u, v] : out) {
            u = label[u];
            v = label[v];
        }
    }
    return out;
}
}
