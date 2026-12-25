/* clang-format off */ /** @brief Перебор на малых графах. @file */
// Input records are N K W L D COUNT, where W=1,L=0 designates the wheel.
// D and COUNT are used only for the final comparison in main().
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Mask = uint32_t; ///< Биты вершин в последовательности слоёв.
using List = vector<pair<int, int>>; ///< Список неориентированных рёбер в виде пар номеров вершин.
constexpr int limit = 24; ///< Вместимость массивов смежности и остаточных степеней.
Mask at(int i) { return Mask(1) << i; }
struct Search {
    int n, w, order, quota;
    array<Mask, limit> adj{}, /**< Соседи. */ permitted{}; ///< Допустимые соседи.
    array<int, limit> b{}; ///< Число недостающих рёбер у каждой вершины.
    vector<vector<int>> maps; ///< Симметрии цикла для колеса или перестановки слоёв для цилиндра.
    List chosen; ///< Рёбра, добавленные в текущей ветви перебора.
    set<List> winners; ///< Канонические дополнения с наименьшим найденным диаметром.
    long long leaves = 0, /**< Все наборы. */ connected = 0; ///< Связные графы.
    int best = limit + 1; ///< Лучший диаметр. До первого связного графа равен limit + 1.
    void change(int i, int j) {
        adj[i] ^= at(j);
        adj[j] ^= at(i);
    }
    Search(int n, int w, int quota, const List& fixed) : n(n), w(w), order(n * w), quota(quota) {
        assert(order<=limit);
        for (int a = 0; a < w; a++) {
            for (int i = 0; i < n; ++i) change(a * n + i, a * n + (i + 1) % n);
            for (auto [i, j] : fixed) change(a * n + i, a * n + j);
        }
        for (int i = 0; i < order; i++) {
            b[i] = quota;
            for (int j = 0; j < order; j++)
                if (i != j && !(adj[i] & at(j)) && (w == 1 || i / n != j / n)) permitted[i] |= at(j);
        }
        vector<int> p(order);
        if (w == 1) {
            for (int s : {1, -1}) for (int a = 0; a < n; a++) {
                    for (int i = 0; i < n; i++) p[i] = (n + a + s * i) % n;
                    maps.push_back(p);
                }
        } else { // Layer permutations leave the local index of each vertex unchanged.
            vector<int> perm(w); iota(perm.begin(), perm.end(), 0);
            do {
                for (int i = 0; i < order; i++) p[i] = n * perm[i / n] + i % n;
                maps.push_back(p);
            } while (next_permutation(perm.begin(), perm.end()));
        }
    }
    List canonical() const {
        List ans, temp;
        for (auto& p : maps) {
            temp.clear();
            for (auto [i, j] : chosen) temp.push_back(minmax(p[i], p[j]));
            sort(temp.begin(), temp.end());
            if (ans.empty() || temp < ans) ans = temp;
        }
        return ans;
    }
    int diameter() const {
        int d = 0;
        for (int root = 0; root < order; root++) {
            Mask seen = at(root), layer = seen;
            int k = 0;
            while (seen != at(order) - 1) {
                Mask next = 0;
                for (Mask u = layer; u; u &= u - 1) next |= adj[__builtin_ctz(u)];
                layer = next & ~seen;
                if (!layer) return -1;
                seen |= layer;
                k++;
            }
            d = max(d, k);
        }
        return d;
    }
    void addset(int i, Mask allowed, int left, Mask open) {
        if (!left) { visit(open & ~at(i)); return; }
        for (Mask m = allowed; m && __builtin_popcount(m) >= left; m &= m - 1) {
            int j = __builtin_ctz(m);
            chosen.emplace_back(i, j);
            change(i, j);
            b[i]--; b[j]--;
            addset(i, m & (m - 1), left - 1, b[j] ? open : open & ~at(j));
            b[i]++; b[j]++;
            change(i, j);
            chosen.pop_back();
        }
    }
    void visit(Mask open) {
        if (!open) {
            leaves++;
            int d = diameter();
            if (d < 0) return;
            connected++;
            if (d < best) { best = d; winners.clear(); }
            if (d == best) winners.insert(canonical());
            return;
        }
        int i = -1; uint64_t fewest = UINT64_MAX;
        Mask options = 0;
        for (Mask bits = open; bits; bits &= bits - 1) {
            int v = __builtin_ctz(bits);
            Mask U = (permitted[v] & open) & ~adj[v];
            int a = __builtin_popcount(U);
            if (a < b[v]) return;
            uint64_t count = 1;
            for (int j = 1; j <= b[v]; j++) count = count * (a + 1 - j) / j;
            if (count < fewest) { i = v; options = U; fewest = count; }
        }
        assert(i>=0&&b[i]>0);
        addset(i, options, b[i], open);
    }
    void run() { visit(at(order) - 1); }
};
/** @brief Сверяет числа классов. @return Ноль при успехе. */ int main() {
    map<pair<int, int>, set<List>> wheels;
    cout << "n,k,w,l,parents,leaves,connected,diameter,classes\n";
    int n, k, w, l, expected;
    long long expected_count;
    while (cin >> n >> k >> w >> l >> expected >> expected_count) {
        pair<int, int> key = {n, k};
        long long leaves = 0, connected = 0, classes = 0;
        int d = limit + 1;
        size_t parents = 0;
        if (w == 1) {
            assert(n>=4&&k>=3&&k<n&&n*k%2==0&&l==0);
            Search h(n, 1, k - 2, {});
            h.run();
            d = h.best; leaves = h.leaves; connected = h.connected; classes = h.winners.size();
            wheels[key] = std::move(h.winners);
        } else {
            assert(w>=2&&l>=1&&l<=n*(w-1)&&n*w*l%2==0);
            assert(wheels.count(key)&&!wheels.at(key).empty());
            parents = wheels.at(key).size();
            for (auto& wheel : wheels.at(key)) {
                Search c(n, w, l, wheel); c.run();
                leaves += c.leaves; connected += c.connected;
                if (c.best < d) { d = c.best; classes = 0; }
                if (c.best == d) classes += c.winners.size();
            }
        }
        cout << n << "," << k << "," << w << "," << l << "," << parents << "," << leaves << "," << connected << "," << d << "," << classes << endl;
        assert(d==expected && classes==expected_count);
        if (n == 8 && k == 3 && w == 1) assert(leaves==31);
        if (n == 6 && k == 3 && w == 2 && l == 1) assert(leaves==2*720);
        if (n == 6 && k == 3 && w == 3 && l == 1) assert(leaves==2*1728000LL);
    }
    assert(cin.eof());
}
/* clang-format on */

// The line numbers above are part of the assert diagnostics.
// Small-instance executable reading of Algorithms 1 and 2, separate from GRE.
/**
 * @file algorithms.cpp
 * @details Проверяет два этапа точного перебора на малых задачах из атласа.
 *
 * Первый этап дополняет цикл хордами. Второй строит копии каждого оптимального
 * колеса и добавляет межслойные рёбра. Скрипт algorithms.py сверяет полученную
 * таблицу CSV с контрольными результатами.
 *
 * @par Запуск
 * Читает контрольные задачи из стандартного ввода и выводит строки CSV.
 *
 * Перед цилиндром требуется задача о колесе с теми же n и k. Для цилиндра
 * суммируются числа классов только по основаниям с общим минимальным диаметром.
 * При включённых проверках assert диаметр и число классов сверяются после вывода строки.
 *
 */

/**
 * @fn Mask at(int i)
 * @brief Выделяет один бит маски вершин.
 *
 * @param[in] i Позиция бита от нуля до числа вершин включительно.
 * @return Маска с единственным установленным битом i.
 */

/**
 * @struct Search
 * @brief Перебирает дополнения основания с заданной добавочной степенью.
 *
 * Объект хранит граф, выбранные рёбра и перестановки вершин. При возврате
 * из каждой ветви граф и остаточные степени восстанавливаются. Минимальный
 * диаметр и канонические списки рёбер сохраняются для всего основания.
 */

/**
 * @var Search::n
 * @brief Число вершин в слое.
 */

/**
 * @var Search::w
 * @brief Число слоёв. Для колеса равно единице.
 */

/**
 * @var Search::order
 * @brief Общее число вершин.
 */

/**
 * @var Search::quota
 * @brief Требуемое число новых рёбер у каждой вершины.
 */

/**
 * @fn void Search::change(int i, int j)
 * @brief Добавляет отсутствующее ребро или удаляет имеющееся при откате.
 *
 * @param[in] i Номер первой вершины.
 * @param[in] j Номер второй вершины, отличный от i.
 */

/**
 * @fn Search::Search(int n, int w, int quota, const List& fixed)
 * @brief Строит основание, маски допустимых соседей и перестановки вершин.
 *
 * @param[in] n Длина цикла в каждом слое.
 * @param[in] w Число копий цикла.
 * @param[in] quota Добавочная степень по хордам или межслойным рёбрам.
 * @param[in] fixed Хорды для каждого слоя. Ссылка на список не сохраняется.
 * @pre Общее число вершин не превышает limit. Хорды различны и не входят в цикл.
 */

/**
 * @fn List Search::canonical() const
 * @brief Приводит выбранные рёбра к каноническому виду по заданным перестановкам.
 *
 * @return Лексикографически наименьший отсортированный список пар с меньшим концом впереди.
 */

/**
 * @fn int Search::diameter() const
 * @brief Ищет максимальное расстояние обходом в ширину из каждой вершины.
 *
 * @return Диаметр графа или -1, если из некоторой вершины достижимы не все остальные.
 */

/**
 * @fn void Search::addset(int i, Mask allowed, int left, Mask open)
 * @brief Выбирает недостающих соседей одной вершины по возрастанию номеров.
 *
 * Вершины с заполненной степенью исключаются из маски. После обхода ветви
 * восстанавливаются степени, смежность и список выбранных рёбер.
 *
 * @param[in] i Вершина, для которой выбираются соседи.
 * @param[in] allowed Соседи, ещё доступные для текущего сочетания.
 * @param[in] left Сколько соседей осталось выбрать для i.
 * @param[in] open Незавершённые вершины, включая i до конца выбора.
 */

/**
 * @fn void Search::visit(Mask open)
 * @brief Проверяет готовый граф или выбирает вершину с наименьшим числом продолжений.
 *
 * Нехватка соседей у любой вершины исключает всю ветвь. В листе только связные
 * графы участвуют в обновлении минимума и множества оптимальных классов.
 *
 * @param[in] open Вершины с положительной остаточной степенью.
 */

/**
 * @fn void Search::run()
 * @brief Начинает перебор с полным множеством вершин.
 *
 * @pre Добавочная степень положительна. Граф содержит только рёбра основания.
 */
