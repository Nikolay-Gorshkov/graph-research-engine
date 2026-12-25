/* clang-format off */ /** @brief Проверка каталогов GRE1. @file */
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <numeric>
#include <algorithm>
#include <unordered_set>
#include <cassert>
#include <iostream>
using namespace std;
using mask = uint64_t; ///< Множество вершин графа с одним битом на вершину.
struct Edge { unsigned char a, /**< Первый конец ребра. */ b; /**< Второй конец ребра. */ };
static_assert(sizeof(Edge) == 2);
/** Выделяет бит. @param[in] i Номер бита. @return Маска. */ inline mask bit(int i) { return mask(1) << i; }
inline int countbit(mask m) { return __builtin_popcountll(m); }
inline int lowest(mask m) { return __builtin_ctzll(m); }
void join(mask* adj, int n, int a, int b) {
    assert(a>=0&&a<n&&b>=0&&b<n&&a!=b);
    assert((adj[a]&bit(b))==0);
    adj[a] |= bit(b); adj[b] |= bit(a);
}
int diameter(const mask* adj, int n, int deg) {
    mask full = (n == 64 ? ~mask(0) : bit(n) - 1);
    int dmax = 0;
    for (int s = 0; s < n; s++) {
        assert(countbit(adj[s])==deg && !(adj[s]&bit(s)));
        mask seen = bit(s), level = seen;
        int depth = 0;
        while (seen != full) {
            mask add = 0;
            while (level) {
                add |= adj[lowest(level)]; level &= level - 1;
            }
            level = add & ~seen; assert(level!=0);
            seen |= level; depth++;
        }
        dmax = max(dmax, depth);
    }
    return dmax;
}
// Compare the entire adjacency code of the chord set under the dihedral action.
void wheels(int n, int k, int d, uint32_t m) {
    const int size = n * (k - 2) / 2, bytes = (n * (n - 1) / 2 + 7) / 8;
    vector<Edge> edges(size);
    vector<vector<int>> maps;
    for (int u = 0; u < n; u++) for (int s : {1, -1}) {
            vector<int> p(n * n);
            for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) {
                    int i = (n + u + s * a) % n, j = (n + u + s * b) % n;
                    if (i > j) swap(i, j);
                    p[a * n + b] = j * (j - 1) / 2 + i;
                }
            maps.push_back(p);
        }
    unordered_set<string> unique;
    unique.reserve(m);
    string img(bytes, '\0'), best;
    for (uint32_t t = 0; t < m; t++) {
        assert(fread(edges.data(),sizeof(Edge),size,stdin)==size_t(size));
        mask adj[64] = {};
        for (int i = 0; i < n; i++) join(adj, n, i, (i + 1) % n);
        for (auto x : edges) { assert(x.a<x.b); join(adj, n, x.a, x.b); }
        assert(diameter(adj,n,k)==d);
        best.clear();
        for (auto& idx : maps) {
            fill(img.begin(), img.end(), 0);
            for (auto x : edges) {
                int z = idx[x.a * n + x.b];
                img[z / 8] |= char(1 << (z % 8));
            }
            if (best.empty() || img < best) best = img;
        }
        assert(unique.insert(best).second);
    }
    assert(unique.size()==m);
}
/** @brief Читает и проверяет пакеты графов. @return Ноль при успехе. */ int main() {
    uint64_t checked = 0; uint32_t batches = 0;
    unsigned char h[6];
    while (true) {
        size_t got = fread(h, 1, sizeof(h), stdin);
        if (!got && feof(stdin)) break;
        assert(got==sizeof(h)); batches++;
        int n = h[0], k = h[1], w = h[2], l = h[3], d = h[4], hd = h[5], total = n * w;
        assert(n>=4&&n<64&&total<=64&&w>=1&&w<=5&&k>=3&&k<n&&(w==1?l==0:l>0)&&l<=total-n&&total*l%2==0);
        uint32_t m = 0;
        for (int j = 0; j < 4; j++) { int b = getchar(); assert(b>=0); m = m * 256 + b; }
        assert(m>0);
        if (w == 1) { wheels(n, k, d, m); checked += m; continue; }
        int chordN = n * (k - 2) / 2, extN = total * l / 2;
        vector<Edge> chords(chordN), ext(extN);
        assert(fread(chords.data(),sizeof(Edge),chordN,stdin)==size_t(chordN));
        mask base[64] = {};
        for (int t = 0; t < w; t++) {
            int q = t * n;
            for (int i = 0; i < n; i++) join(base, total, q + i, q + (i + 1) % n);
            for (auto x : chords) { assert(x.a<n&&x.b<n); join(base, total, q + x.a, q + x.b); }
        } // The first n rows describe one isolated copy before the external edges are added.
        assert(diameter(base,n,k)==hd);
        vector<int> p(w); iota(p.begin(), p.end(), 0);
        vector<vector<int>> maps;
        do {
            vector<int> a(total);
            for (int j = 0; j < total; j++) a[j] = p[j / n] * n + j % n;
            maps.push_back(a);
        } while (next_permutation(p.begin(), p.end()));
        unordered_set<string> unique;
        unique.reserve(m);
        vector<int> codes(extN), best;
        for (uint32_t t = 0; t < m; t++) {
            assert(fread(ext.data(),sizeof(Edge),extN,stdin)==size_t(extN));
            mask adj[64];
            copy(base, base + total, adj);
            for (auto x : ext) {
                assert(x.a/n!=x.b/n);
                join(adj, total, x.a, x.b);
            }
            assert(diameter(adj,total,k+l)==d);
            best.clear();
            for (auto& idx : maps) {
                for (int j = 0; j < extN; j++) {
                    int a = idx[ext[j].a], b = idx[ext[j].b];
                    codes[j] = 64 * min(a, b) + max(a, b);
                }
                sort(codes.begin(), codes.end());
                if (best.empty() || codes < best) best = codes;
            }
            // Hash collisions cannot identify two graphs. The whole canonical code is compared.
            assert(unique.emplace(reinterpret_cast<const char*>(best.data()),best.size()*sizeof(int)).second);
            checked++;
        }
        assert(unique.size()==m);
    }
    cout << batches << " " << checked << "\n";
}
/* clang-format on */

// The line numbers above are part of the assert diagnostics.
// Independent verification after GRE1 decoding. One stream per run-492 shard.
/**
 * @file catalog.cpp
 * @details Проверяет графы из декодированных каталогов колёс и цилиндров серии run-492.
 *
 * Скрипты wheel_catalogs.py и catalogs.py передают двоичные пакеты через
 * стандартный ввод. Для каждого графа проверяются степени и диаметр, а внутри
 * пакета сравниваются канонические коды с учётом разрешённых перестановок.
 *
 * @warning Требуются активные проверки assert. Часть операций чтения входного
 *          потока и добавления кодов в множество выполняется внутри assert.
 *
 * @par Запуск
 * Читает пакеты до конца потока и выводит числа пакетов и проверенных графов.
 *
 * Заголовок содержит шесть байтов (n, k, w, l, диаметр графа, диаметр основания)
 * и четырёхбайтовое число графов старшим байтом вперёд. Для колёс следуют
 * отдельные списки хорд. Для цилиндров передаётся один общий список хорд,
 * затем по списку внешних рёбер на граф. Перестановки слоёв сохраняют локальные
 * номера вершин. Уникальность проверяется отдельно в каждом пакете.
 *
 */

/**
 * @struct Edge
 * @brief Хранит два однобайтовых номера концов ребра в порядке входного потока.
 */

/**
 * @fn inline int countbit(mask m)
 * @brief Определяет размер множества вершин.
 *
 * @param[in] m Маска множества.
 * @return Число установленных битов.
 */

/**
 * @fn inline int lowest(mask m)
 * @brief Находит вершину с наименьшим номером в непустом множестве.
 *
 * @param[in] m Ненулевая маска вершин.
 * @return Индекс младшего установленного бита.
 */

/**
 * @fn void join(mask* adj, int n, int a, int b)
 * @brief Добавляет ребро в обе строки смежности.
 *
 * @param[in,out] adj Массив масок соседей, принадлежащий вызывающему коду.
 * @param[in] n Число вершин в графе.
 * @param[in] a Номер первого конца.
 * @param[in] b Номер второго конца.
 * @pre Концы различны, принадлежат графу и ещё не смежны.
 */

/**
 * @fn int diameter(const mask* adj, int n, int deg)
 * @brief Вычисляет диаметр обходом в ширину из каждой вершины.
 *
 * Проверки assert контролируют степень, отсутствие петель и достижимость
 * всех вершин из каждой начальной точки.
 *
 * @param[in] adj Строки смежности проверяемого графа.
 * @param[in] n Число вершин от 1 до 64.
 * @param[in] deg Ожидаемая степень каждой вершины.
 * @return Наибольшее из кратчайших расстояний между вершинами.
 * @pre Граф связен, все номера соседей меньше n.
 */

/**
 * @fn void wheels(int n, int k, int d, uint32_t m)
 * @brief Читает наборы хорд и проверяет колёса одного пакета.
 *
 * Для поворотов и отражений цикла заранее вычисляются позиции пар вершин
 * в битовой строке. Наименьшая строка определяет класс набора хорд.
 * Повтор класса внутри пакета нарушает проверку уникальности.
 *
 * @param[in] n Число вершин на цикле.
 * @param[in] k Требуемая степень колеса.
 * @param[in] d Ожидаемый диаметр.
 * @param[in] m Число колёс в потоке.
 * @pre Каждое колесо задано n(k − 2)/2 хордами с меньшим номером конца впереди.
 */
