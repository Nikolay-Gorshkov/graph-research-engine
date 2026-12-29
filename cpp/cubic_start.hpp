/**
 * @file cubic_start.hpp
 * @brief Начальные паросочетания для кубических колёс.
 *
 * Доказательства, происхождение затравок и независимая проверка в docs/wheel36.md.
 */
#pragma once
#include "search_graph.hpp"
#include <random>

namespace gre::search {
/**
 * @brief Удаляет пары позиций цикла и соединяет освободившихся партнёров.
 *
 * Список удалений относится к нумерации на текущем шаге. Допустимость и диаметр
 * промежуточных колёс проверены для конкретных последовательностей в cubic_start().
 * @param[in] n Требуемый порядок.
 * @param[in] chords Хорды исходного колеса.
 * @param[in] drop Пары удаляемых позиций по возрастанию внутри каждой пары.
 * @return Хорды в нумерации укороченного цикла.
 */
inline Edges shorten_cubic(int n, Edges chords, const Edges& drop) {
    for (auto [a, b] : drop) {
        if (int(chords.size()) * 2 == n)
            break;
        auto rem = [=](int v) { return v - (v > a) - (v > b); };
        Edges next;
        int other = -1;
        for (auto [i, j] : chords) {
            if (i == a && j == b)
                continue;
            if (i == a || i == b || j == a || j == b) {
                int v = rem((i == a || i == b) ? j : i);
                if (other < 0)
                    other = v;
                else
                    next.push_back(edge(v, other));
            } else {
                next.emplace_back(rem(i), rem(j));
            }
        }
        chords = std::move(next);
    }
    return chords;
}

/**
 * @brief Строит паросочетание по периодической записи LCF.
 * @param[in] n Число вершин.
 * @param[in] shift Период сдвигов до партнёра.
 * @return Список хорд без повторения обратных направлений.
 */
inline Edges cubic_period(int n, const std::vector<int>& shift) {
    Edges chords;
    for (int i = 0; i < n; ++i) {
        int j = (i + shift[i % shift.size()]) % n;
        if (i < j)
            chords.emplace_back(i, j);
    }
    return chords;
}

/**
 * @brief Строит кубическое колесо логарифмического диаметра за линейное время.
 *
 * На нечётном числе пар t два шага переводят индекс i в 2i либо 2i+1 по модулю t.
 * Две хорды, совпадающие с циклом, заменяем. Для чётного m добавляем ещё одну пару.
 * @param[in] n Чётное число вершин, не меньше шести.
 * @return Хорды колеса диаметра не больше 2 ceil(log2(n/2)) + 5.
 */
inline Edges cubic_binary(int n) {
    const int m = n / 2, t = m % 2 ? m : m - 1;
    Edges chords;
    chords.reserve(m);
    for (int i = 0; i < m; ++i) {
        int j = 2 * i % t;
        if (i == 0)
            j = t - 2;
        else if (i == t - 1)
            j = t % m;
        chords.push_back(edge(2 * i, 2 * j + 1));
    }
    return chords;
}

/**
 * @brief Дополняет цикл паросочетанием, избегая коротких циклов.
 *
 * Хорда разрешена только между вершинами на расстоянии больше r. Если такой
 * свободной пары с данным концом нет, обмениваем одну далёкую хорду на две.
 * Проверяем покрытие графа из двух концов ребра. Резервный двоичный граф
 * сохраняет логарифмическую оценку даже при неудаче всех трёх попыток.
 * @param[in] n Чётное число вершин, не меньше 134.
 * @return Хорды колеса диаметра не больше 2 ceil(log2(n/2)) + 5.
 */
inline Edges cubic_growth(int n) {
    const int r = std::min(6, int(std::bit_width(unsigned(n))) - 4);
    const int limit = std::bit_width(unsigned(n / 2 - 1)) + 2;
    std::vector<int> mate(n), available(n), seen(n), queue(n);
    // Собственный генератор не изменяет состояние локального поиска.
    std::mt19937 rng(20261229u + n);
    int tick = 0;
    // Источники лежат в начале очереди. Метки исключают очистку за O(n) на каждой хорде.
    auto visit = [&](int size, int depth) {
        ++tick;
        for (int i = 0; i < size; ++i)
            seen[queue[i]] = tick;
        int head = 0;
        for (int level = 0; level < depth && head < size && size < n; ++level) {
            const int end = size;
            while (head < end) {
                int u = queue[head++];
                for (int v : {u == 0 ? n - 1 : u - 1, u + 1 == n ? 0 : u + 1, mate[u]}) {
                    if (v >= 0 && seen[v] != tick) {
                        seen[v] = tick;
                        queue[size++] = v;
                    }
                }
            }
        }
        return size == n;
    };
    for (int trial = 0; trial < 3; ++trial) {
        std::iota(available.begin(), available.end(), 0);
        std::fill(mate.begin(), mate.end(), -1);
        for (int i = n; i > 1; --i)
            std::swap(available[i - 1], available[rng() % i]);
        for (int rem = n; rem > 0; rem -= 2) {
            int x = available[rem - 1], k = rem - 2;
            queue[0] = x;
            visit(1, r);
            while (k >= 0 && seen[available[k]] == tick)
                --k;
            if (k >= 0) {
                int y = available[k];
                mate[x] = y;
                mate[y] = x;
                available[k] = available[rem - 2];
            } else {
                // Все свободные вершины близки к x. Вне двух шаров найдётся целая хорда.
                int y = available[rem - 2];
                queue[0] = x;
                queue[1] = y;
                visit(2, r);
                int u = 0;
                while (u < n && (mate[u] < 0 || seen[u] == tick || seen[mate[u]] == tick))
                    ++u;
                check(u < n, "Не найдена далёкая хорда");
                int v = mate[u];
                mate[x] = u;
                mate[u] = x;
                mate[y] = v;
                mate[v] = y;
            }
        }
        for (int k = 0; k < 8; ++k) {
            queue[0] = n * k / 8;
            queue[1] = queue[0] + 1;
            if (visit(2, limit)) {
                Edges chords;
                chords.reserve(n / 2);
                for (int i = 0; i < n; ++i)
                    if (i < mate[i])
                        chords.emplace_back(i, mate[i]);
                return chords;
            }
        }
    }
    return cubic_binary(n);
}

/**
 * @brief Строит кубические колёса на 72–132 вершинах.
 *
 * Сначала проверяются короткие периоды, затем применяется общая цепь
 * сокращений графа Exoo. Нижнюю оценку даёт только отдельный расчёт границы.
 * @param[in] n Чётный порядок от 72 до 132.
 * @return Паросочетание, которое вместе с циклом даёт диаметр не более семи.
 */
inline Edges cubic_six(int n) {
    if (n == 96)
        return cubic_period(n, {28, 73, 23, 80, 68, 16});
    if (n == 98)
        return cubic_period(n, {74, 49, 31, 87, 24, 67, 11});
    if (n == 100)
        return cubic_period(n, {29, 91, 9, 50, 71});
    if (n == 102)
        return cubic_period(n,
                            {38, 82, 90, 51, 64, 20, 56, 12, 82, 88, 21, 46, 14, 71, 81, 20, 31});
    if (n == 104)
        return cubic_period(n, {25, 70, 87, 15, 42, 89, 34, 62, 52, 92, 12, 17, 79});
    if (n == 108)
        return cubic_period(
            n, {54, 86, 59, 68, 91, 17, 41, 49, 91, 17, 76, 67, 94, 54, 32, 22, 14, 40});
    if (n == 110)
        return cubic_period(n, {80, 85, 13, 30, 97, 49, 55, 34, 76, 25, 61});
    // В порядке возрастания первых концов хорд нужны только вторые концы.
    // Первый конец — первая ещё не использованная позиция цикла.
    Edges chords;
    std::vector<bool> used(132);
    int i = 0;
    for (int j : {31,  93, 75,  18,  115, 39,  57, 108, 96,  128, 77,  22,  113, 30,  103, 48, 82,
                  126, 42, 105, 70,  36,  92,  81, 117, 60,  40,  87,  107, 52,  125, 99,  46, 86,
                  97,  54, 111, 130, 62,  95,  71, 116, 79,  91,  102, 69,  124, 76,  106, 90, 114,
                  98,  83, 131, 88,  110, 100, 84, 109, 121, 127, 122, 119, 120, 123, 129}) {
        while (used[i])
            ++i;
        used[j] = true;
        chords.emplace_back(i++, j);
    }
    return shorten_cubic(n, std::move(chords),
                         {{100, 119}, {28, 87}, {75, 83},  {33, 77},  {10, 72},  {68, 101},
                          {21, 79},   {32, 68}, {79, 111}, {38, 109}, {58, 105}, {78, 106},
                          {101, 105}, {24, 96}, {1, 10},   {15, 21},  {18, 69},  {8, 43},
                          {37, 79},   {7, 65},  {37, 89},  {17, 39},  {1, 56},   {4, 72},
                          {5, 77},    {3, 46},  {1, 58},   {0, 12},   {0, 6},    {0, 9}});
}

/**
 * @brief Подбирает проверенную конфигурацию хорд малого диаметра.
 * @param[in] n Чётное число вершин.
 * @return Хорды колеса или пустой набор для перехода к хордальным кольцам.
 */
inline Edges cubic_start(int n) {
    if (n == 192)
        return cubic_period(
            n, {156, 17, 175, 96, 87, 66, 114, 126, 78, 180, 149, 105, 36, 12, 96, 43});
    // Графы Exoo, Bhakar, Mizuno в нумерации по гамильтонову циклу.
    if (n == 196)
        return cubic_period(n, {118, 22, 53, 33, 146, 91, 78, 158, 163, 174, 50, 38, 105, 143});
    if (n == 200)
        return cubic_period(n, {77, 100, 123, 140, 87, 166, 100, 112, 89, 40,  155, 100, 130,
                                60, 100, 45,  113, 70, 60,  88,  100, 34, 111, 140, 160});
    if (n == 208)
        return cubic_period(n, {27, 181, 192, 120, 104, 172, 198, 138, 42, 160, 33,  61,  16,
                                48, 160, 70,  191, 175, 48,  88,  147, 36, 10,  104, 166, 17});
    if (n >= 134)
        return cubic_growth(n);
    if (n >= 72)
        return cubic_six(n);
    if (n < 16)
        return {};
    // Конфигурации на 16–20 вершинах найдены базовой версией GRE.
    if (n == 16)
        return {{0, 10}, {1, 12}, {2, 6}, {3, 13}, {4, 9}, {5, 14}, {7, 11}, {8, 15}};
    if (n == 18)
        return {{0, 6}, {1, 12}, {2, 9}, {3, 15}, {4, 10}, {5, 14}, {7, 16}, {8, 13}, {11, 17}};
    if (n == 20)
        return {{0, 7},  {1, 11}, {2, 15}, {3, 19},  {4, 9},
                {5, 12}, {6, 16}, {8, 14}, {10, 17}, {13, 18}};
    // Три графа M. V. Prizmic из приложения B к arXiv:2612.04745.
    if (n <= 34)
        return shorten_cubic(n,
                             {{0, 6},
                              {1, 22},
                              {2, 29},
                              {3, 16},
                              {4, 10},
                              {5, 26},
                              {7, 15},
                              {8, 30},
                              {9, 21},
                              {11, 33},
                              {12, 28},
                              {13, 24},
                              {14, 20},
                              {17, 23},
                              {18, 32},
                              {19, 27},
                              {25, 31}},
                             {{12, 20}, {15, 21}, {0, 12}, {19, 20}, {14, 19}, {16, 17}});
    if (n == 36)
        return {{0, 8},   {1, 17},  {2, 11},  {3, 30},  {4, 24},  {5, 33},
                {6, 14},  {7, 19},  {9, 25},  {10, 31}, {12, 21}, {13, 28},
                {15, 23}, {16, 32}, {18, 26}, {20, 29}, {22, 34}, {27, 35}};
    if (n == 38)
        return {{0, 10},  {1, 16},  {2, 32},  {3, 26},  {4, 20},  {5, 36},  {6, 14},
                {7, 31},  {8, 17},  {9, 25},  {11, 21}, {12, 33}, {13, 27}, {15, 23},
                {18, 34}, {19, 28}, {22, 30}, {24, 35}, {29, 37}};
    if (n <= 56)
        return shorten_cubic(
            n, cubic_period(56, {10, 26, 46, 30}),
            {{1, 29}, {16, 47}, {7, 32}, {19, 47}, {8, 35}, {25, 34}, {24, 25}, {17, 33}});
    if (n == 58)
        return cubic_period(58, {42, 19, 36, 47, 29, 10, 49, 20, 32, 22, 35, 26, 11, 16, 29,
                                 48, 23, 29, 36, 9,  39, 11, 31, 47, 27, 22, 9,  38, 49});
    if (n == 60)
        return cubic_period(60, {6, 38, 26, 42, 13, 18, 54, 47, 34, 22});
    if (n == 62)
        return cubic_period(62, {31, 18, 8, 45, 31, 19, 54, 45, 8,  19, 54, 31, 11, 48, 42, 31,
                                 54, 17, 8, 44, 33, 17, 29, 51, 43, 20, 54, 31, 43, 8,  14});
    if (n == 64)
        return cubic_period(64, {24, 49, 15, 8, 40, 25, 55, 8, 40, 17, 47, 56, 24, 9, 39, 56});
    // Граф фон Конты и Алегре, Фиола, Йебры порядка 70.
    return shorten_cubic(n, {{0, 9},   {1, 55},  {2, 35},  {3, 15},  {4, 41},  {5, 31},  {6, 57},
                             {7, 24},  {8, 64},  {10, 47}, {11, 39}, {12, 52}, {13, 23}, {14, 59},
                             {16, 45}, {17, 65}, {18, 29}, {19, 38}, {20, 56}, {21, 33}, {22, 68},
                             {25, 37}, {26, 44}, {27, 60}, {28, 69}, {30, 51}, {32, 46}, {34, 62},
                             {36, 50}, {40, 61}, {42, 67}, {43, 54}, {48, 58}, {49, 66}, {53, 63}},
                         {{1, 55}, {5, 55}});
}
} // namespace gre::search
