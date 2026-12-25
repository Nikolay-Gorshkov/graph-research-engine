/* clang-format off */ /** @brief Перебор семислойных цилиндров. @file */
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdint>
#include <iostream>
#include <set>
#include <string>
#include <vector>
using namespace std;
using mask = uint64_t; ///< Множество вершин в младших 42 битах.
using six = array<int, 6>; ///< Шесть локальных меток или масок смежности одного слоя.
using seven = array<int, 7>; ///< Семь значений, по одному на слой.
using graph = array<mask, 42>; ///< Замкнутые окрестности всех вершин в порядке слоёв.
constexpr mask all = (1ULL << 42) - 1; ///< Маска всех 42 вершин.
array<seven, 7> X{}; ///< Симметричная матрица кратностей межслойных рёбер с нулевой диагональю.
seven rem{6, 6, 6, 6, 6, 6, 6}; ///< Число ещё не распределённых внешних рёбер у каждого слоя.
int trials = 0, /**< Построено матриц. */ possible = 0; ///< Допустимо при полных слоях.
set<string> types; ///< Канонические коды допустимых матриц с точностью до перестановки слоёв.
vector<six> local[2]; ///< Различные локальные матрицы смежности призмы P и двудольного графа Q.
int mate[42]; ///< Единственный внешний сосед каждой вершины для текущей проекции.

void link_projection() {
    int links[7] = {};
    for (int a = 0; a < 7; a++)
        for (int b = a + 1; b < 7; b++)
            for (int j = 0; j < X[a][b]; j++) {
                int u = 6 * a + links[a]++, v = 6 * b + links[b]++;
                mate[u] = v; mate[v] = u;
            }
    for (int n : links) assert(n==6);
}

/** Выделяет бит. @param[in] i Номер бита. @return Маска. */ constexpr mask bit(int i) { return 1ULL << i; }
mask extend(mask from, const graph& rows) {
    mask out = 0;
    for (mask active = from; active; active &= active - 1)
        out |= rows[__builtin_ctzll(active)];
    return out;
}
graph upper() {
    graph g;
    for (int x = 0; x < 42; x++) g[x] = (63ULL << (x / 6 * 6)) | bit(mate[x]);
    return g;
}

// Every row contains the source, so four applications give reachability in <=4.
bool short_paths(const graph& g) {
    for (int x = 0; x < 42; x++) {
        mask reach = g[x];
        for (int step = 1; step < 4; step++) reach = extend(reach, g);
        if (reach != all) return false;
    }
    return true;
}

void projection() {
    trials++;
    link_projection();
    if (!short_paths(upper())) return;
    possible++;
    seven s = {0, 1, 2, 3, 4, 5, 6};
    string best(21, '9');
    do {
        int pos = 0;
        string t(21, '0');
        for (int a = 0; a < 7; a++) for (int b = a + 1; b < 7; b++) t[pos++] += X[s[a]][s[b]];
        best = min(best, t);
    } while (next_permutation(s.begin(), s.end()));
    types.insert(best);
}
void step(int a, int b) {
    if (a == 6) { if (!rem[a]) projection(); return; }
    if (b == 7) { if (!rem[a]) step(a + 1, a + 2); return; }
    int low = (!a && b > 1 ? X[0][b - 1] : 0), high = min(rem[a], rem[b]);
    if (b == 6) low = max(low, rem[a]);
    for (int r = low; r <= high; r++) {
        rem[a] -= r; rem[b] -= r; X[a][b] = X[b][a] = r;
        step(a, b + 1);
        rem[a] += r; rem[b] += r;
    }
}
void placements() {
    set<six> options[2];
    six s = {0, 1, 2, 3, 4, 5};
    do {
        six p = {}, q = {};
        for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) {
                if (abs(s[i] - s[j]) == 2 || abs(s[i] - s[j]) == 3 || abs(s[i] - s[j]) == 4) p[i] |= (1 << j);
                if ((s[i] ^ s[j]) & 1) q[i] |= (1 << j);
            }
        options[0].insert(p);
        options[1].insert(q);
    } while (next_permutation(s.begin(), s.end()));
    for (int i = 0; i < 2; i++) local[i].assign(options[i].begin(), options[i].end());
    assert(local[0].size()==60 && local[1].size()==10);
}
array<long, 7> visits; ///< Число прошедших проверку частичных размещений после замены каждого слоя.
int parent; ///< Выбор основания для всех слоёв. Ноль соответствует P, единица соответствует Q.
bool complete; ///< Признак проекции с одним ребром между каждой парой слоёв.
seven order; ///< Порядок замены полных слоёв копиями основания.
int prio[7]; ///< Сумма квадратов кратностей в строке X. Большие значения рассматриваются раньше.
void enumerate(int depth, graph& g) {
    int a = order[depth];
    for (const six& row : local[parent]) {
        for (int i = 0; i < 6; i++)
            g[6 * a + i] = bit(mate[6 * a + i]) | bit(6 * a + i) | (mask(row[i]) << (6 * a));
        if (short_paths(g)) {
            visits[depth]++;
            if (depth != 6) enumerate(depth + 1, g);
        }

    }
    for (int i = 6 * a; i < 6 * a + 6; i++) g[i] = bit(mate[i]) | (63ULL << (6 * a));
}
/** @brief Печатает числа размещений. @return Ноль при успехе. */ int main() {
    placements(); step(0, 1);
    cerr << "matrices sorted-row " << trials << ", cliques reach <=4 " << possible << ", types " << types.size() << endl;
    assert(trials==72721 && possible==2059 && types.size()==23);
    cout << "type,H,layer_order,s1,s2,s3,s4,s5,s6,s7\n";
    for (auto& t : types) {
        int pos = 0;
        for (int a = 0; a < 7; a++) for (int b = a + 1; b < 7; b++) X[a][b] = X[b][a] = t[pos++] - '0';
        link_projection(); complete = (t == string(21, '1'));
        for (int a = 0; a < 7; a++) {
            order[a] = a; prio[a] = 0;
            for (int b = 0; b < 7; b++) prio[a] += X[a][b] * X[a][b];
        }
        stable_sort(order.begin(), order.end(), [](int a, int b) { return prio[a] > prio[b]; });
        for (parent = 0; parent < 2; parent++) {
            graph g = upper(); visits.fill(0);
            enumerate(0, g);
            cout << t << "," << (parent ? "Q" : "P") << ",";
            for (int id : order) cout << id;
            for (long n : visits) cout << "," << n;
            cout << endl;
            assert(visits[6]==(parent && complete?420:0));
        }
    }
}
/* clang-format on */

// The line numbers above are part of the assert diagnostics.
// Explicit enumeration for the two six-vertex parents. No first-layer shortcut.
/**
 * @file seven.cpp
 * @details Перебирает размещения двух шестивершинных оснований в семи слоях.
 *
 * Проекция задаёт число рёбер между каждой парой слоёв. Перебор сначала
 * проверяет диаметр с полными графами в слоях, затем поочерёдно заменяет их
 * выбранным основанием. Числа прошедших проверку размещений по глубинам
 * сверяются в verify.py с results/seven.csv.
 *
 * @par Запуск
 * Выводит статистику проекций и таблицу размещений по типам и основаниям.
 *
 * Сводка направляется в стандартный поток ошибок, строки CSV в стандартный
 * вывод. Проверки assert сверяют числа проекций и полных размещений.
 *
 */

/**
 * @fn void link_projection()
 * @brief Строит внешнее паросочетание по матрице кратностей X.
 *
 * Для каждого ребра берётся очередная свободная вершина на каждом конце
 * проекции. Результат сохраняется в mate.
 *
 * @pre Каждая строка X имеет сумму шесть, диагональ нулевая, матрица симметрична.
 */

/**
 * @fn mask extend(mask from, const graph& rows)
 * @brief Расширяет множество достижимых вершин на один шаг.
 *
 * @param[in] from Исходное множество вершин.
 * @param[in] rows Замкнутые окрестности графа.
 * @return Объединение окрестностей всех исходных вершин.
 */

/**
 * @fn graph upper()
 * @brief Заменяет каждый слой полным графом при фиксированном паросочетании.
 *
 * @pre Внешние соседи mate заданы для всех вершин.
 * @return Замкнутые окрестности графа, содержащего все последующие варианты рёбер.
 */

/**
 * @fn bool short_paths(const graph& g)
 * @brief Проверяет ограничение на диаметр для текущего размещения.
 *
 * @param[in] g Замкнутые окрестности графа.
 * @return Истина, если из каждой вершины все остальные достижимы за четыре шага.
 */

/**
 * @fn void projection()
 * @brief Проверяет готовую проекцию и сохраняет её канонический код.
 *
 * Если даже полные слои не обеспечивают диаметр до четырёх, замена их
 * основаниями не поможет. Для остальных проекций выбирается лексикографически
 * наименьшая запись верхнего треугольника по всем перестановкам слоёв.
 */

/**
 * @fn void step(int a, int b)
 * @brief Заполняет верхний треугольник X с суммой шесть в каждой строке.
 *
 * Первая строка упорядочена по неубыванию. Каждая запись уменьшает два
 * остатка степени, которые восстанавливаются при возврате.
 *
 * @param[in] a Текущая строка. На строке 6 проверяется последний остаток.
 * @param[in] b Текущий столбец. Значение 7 означает конец строки.
 */

/**
 * @fn void placements()
 * @brief Получает разные размеченные копии двух оснований на шести вершинах.
 *
 * Перестановки меток задают призму P как дополнение шестичленного цикла
 * и полный двудольный граф Q по чётности меток. Совпадающие матрицы
 * смежности удаляются перед заполнением local.
 */

/**
 * @fn void enumerate(int depth, graph& g)
 * @brief Подставляет очередной слой и продолжает перебор при диаметре до четырёх.
 *
 * Последующие замены могут лишь удалить рёбра, поэтому не прошедшую проверку
 * ветвь можно отбросить. Счётчик visits учитывает размещения до факторизации
 * по симметриям полученного графа.
 *
 * @param[in] depth Позиция слоя в порядке перебора от 0 до 6.
 * @param[in,out] g Замкнутые окрестности. Ещё не выбранные слои полны.
 * @post Перед возвратом текущий слой снова становится полным.
 */
