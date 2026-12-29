/**
 * @file
 * Исключение диаметра два для N=6, K=3, W=5, L=3 при любом колесе.
 * c++ -std=c++17 -O3 research/check_deficit.cpp -o /tmp/check_deficit
 * /tmp/check_deficit
 *
 * Дополнение кубического колеса на шести вершинах есть C6 или две
 * тройки. Достаточно проверить призму и K3,3. Внутреннюю нумерацию
 * каждого слоя можно выбирать независимо: переходы произвольны.
 *
 * Выделим слой X (вершины 24..29). Сначала выбираем четыре матрицы
 * его контактов с остальными слоями. Затем достраиваем граф, в первую
 * очередь удовлетворяя ещё не покрытые пары с одним концом в X.
 * Внутри любого слоя расстояния уже не превосходят двух. Поэтому
 * достаточно покрыть из каждой вершины ровно 24 внешние цели.
 *
 * roots — число четвёрок матриц, принятых по степеням, симметриям
 * и начальным потерям. screened — остаток после подсчёта недостающих
 * путей в X. Это контроль обхода, не число классов изоморфизма.
 * При любом найденном решении поиск прерывается с ошибкой.
 */
#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Six = std::array<int, 6>;
constexpr Six vertices{0, 1, 2, 3, 4, 5};
constexpr int outer = (1 << 24) - 1;

int count(int mask) {
    return static_cast<int>(std::bitset<30>(mask).count());
}
int first(int mask) {
    return __builtin_ctz(static_cast<unsigned>(mask));
}
int layer(int x) {
    return 63 << (6 * (x / 6));
}

Six transpose(const Six& a) {
    Six b{};
    for (int x : vertices)
        for (int y : vertices)
            if (a[x] & (1 << y))
                b[y] |= 1 << x;
    return b;
}

Six reorder(const Six& a, const Six& p) {
    Six b{};
    for (int x : vertices)
        b[x] = a[p[x]];
    return b;
}

std::vector<Six> symmetries(const Six& h) {
    std::vector<Six> group;
    Six p = vertices;
    do {
        if (reorder(transpose(reorder(h, p)), p) == h)
            group.push_back(p);
    } while (std::next_permutation(p.begin(), p.end()));
    return group;
}

// Из x выходят 3 прямых, 2·3·3 смешанных и 3·2 двойных перехода
// без немедленного возврата. На 24 цели есть 27 маршрутов, значит
// повторов и уходов обратно в свой слой вместе не более трёх.
// Для пары слоёв считаем уже известные потери. Строка a[x] содержит
// соседей x в другом слое, b — транспонированная матрица.
Six waste(const Six& h, const Six& a, const Six& b) {
    Six result{};
    for (int x : vertices) {
        int hits = a[x], paths = 4 * count(a[x]);
        for (int y : vertices) {
            if (h[x] & (1 << y)) {
                hits |= a[y];
                paths += count(a[y]);
            }
            if (a[x] & (1 << y)) {
                hits |= h[y];
                paths += count(b[y]) - 1; // лишние возвраты в исходный слой
            }
        }
        result[x] = paths - count(hits);
    }
    return result;
}

struct Contacts {
    Six from_x;
    Six to_x;
    Six loss;
    Six degree;
};

// Между слоями от 3 до 6 рёбер.
// При e рёбрах прямые и смешанные пути покрывают не более 7e пар.
// У каждой промежуточной вершины в третьем слое числа контактов a,b
// удовлетворяют ab ≤ 2(a+b)/3, так как a+b ≤ 3. Всего таких контактов
// 36−2e. Для e≤2 имеем 7e+2(36−2e)/3 < 36.
//
// В строке максимум две единицы: три дали бы 12 путей на шесть целей.
// Если в строке две, в трёх соседних с ней по колесу строках суммарно
// не более одной, иначе потеря >3. Остаются две строки, значит e≤7.
// При e=7 строки веса два образуют независимую тройку, а потому каждая
// из остальных смежна со всеми тремя. В строке веса один тогда выходит
// 4+6=10 путей на шесть целей, вновь потеря >3.
struct Catalog {
    Six h{};
    std::vector<Six> group;
    std::array<std::vector<Contacts>, 7> initial, other;
    std::array<std::vector<Contacts>, 4096> last;
    explicit Catalog(bool bipartite) {
        for (int i : vertices)
            for (int j : vertices) {
                if (i != j && (bipartite ? i / 3 != j / 3 : i / 3 == j / 3 || i % 3 == j % 3))
                    h[i] |= 1 << j;
            }
        group = symmetries(h);
        Six a{};
        enumerate(a, 0, 0);
    }

    // Кандидаты хранятся с точностью до автоморфизмов второго слоя.
    // Для первой матрицы разрешена ещё и перенумерация X. Проверка
    // минимальности b под действием обеих групп не меняет порядок
    // остальных слоёв: он зависит только от числа контактов с X.
    void enumerate(Six& a, int i, int e) {
        if (i < 6) {
            for (int mask = 0; mask < 64; ++mask) {
                int degree = count(mask);
                if (degree > 2 || e + degree > 6)
                    continue;
                a[i] = mask;
                enumerate(a, i + 1, e + degree);
            }
            return;
        }
        if (e < 3)
            return;
        auto b = transpose(a);
        for (int value : b)
            if (count(value) > 2)
                return;
        for (const auto& p : group)
            if (reorder(b, p) < b)
                return;
        auto loss = waste(h, a, b);
        for (int value : loss)
            if (value > 3)
                return;
        for (int value : waste(h, b, a))
            if (value > 3)
                return;
        Six degree{};
        int code = 0;
        for (int x : vertices) {
            degree[x] = count(a[x]);
            code = 4 * code + degree[x];
        }
        Contacts item{a, b, loss, degree};
        other[e].push_back(item);
        last[code].push_back(item);
        for (const auto& p : group) {
            auto relabelled = transpose(reorder(a, p));
            for (const auto& q : group)
                if (reorder(relabelled, q) < b)
                    return;
        }
        initial[e].push_back(item);
    }
};

struct Completion {
    std::array<int, 30> adj{}, free{};
    std::array<int, 24> need{};
    // need[y] — маска ещё недоступных из y вершин X. Так как все
    // переходы из X уже заданы, она меняется только при добавлении
    // ребра с концом y. Добавление yz расходует один конец у y
    // и делает доступными все вершины linked(z).
    //
    // spare[x] — сколько путей из вершины 24+x выделенного слоя
    // ещё можно потратить на повторы внешних целей.
    Six spare{};

    int linked(int u) const {
        return adj[u] >> 24;
    }

    // При добавлении ещё одного инцидентного ребра появится до семи
    // целей (новый сосед и его соседи). Через уже имеющегося соседа
    // появится не больше целей, чем у него осталось свободных мест.
    bool possible(int x) const {
        int hits = adj[x], left = 7 * free[x];
        for (int m = adj[x]; m; m &= m - 1) {
            int z = first(m);
            hits |= adj[z];
            left += free[z];
        }
        return count(hits & ~layer(x)) + left >= 24;
    }

    void join(int x, int y) {
        adj[x] |= 1 << y;
        --free[x];
        // Каждый путь из X через x в y к уже покрытой цели
        // расходует ещё одну единицу запаса соответствующего корня.
        for (int m = linked(x) & ~need[y]; m; m &= m - 1)
            --spare[first(m)];
        need[y] &= ~linked(x);
    }

    bool search() const {
        int tight = 0;
        for (int x : vertices) {
            if (spare[x] < 0)
                return false; // одно ребро могло потратить две единицы
            if (!spare[x])
                tight |= 1 << x;
        }
        int from = -1, options = 0, best = 4;
        for (int y = 0; y < 24; ++y) {
            if (count(need[y]) > 2 * free[y])
                return false;
            for (int m = need[y]; m; m &= m - 1) {
                // Все соседи корня x известны. Для ещё не покрытой
                // пары x,y осталось лишь соединить y с одним из них.
                // Существующее ребро yz уже сняло бы x из need[y].
                // Если у корня запас исчерпан, путь из него
                // к ранее достигнутой цели невозможен.
                int opts = 0;
                for (int s = adj[24 + first(m)] & outer & ~layer(y); s; s &= s - 1) {
                    int z = first(s);
                    if (free[z] && !(tight & ((linked(z) & ~need[y]) | (linked(y) & ~need[z]))))
                        opts |= 1 << z;
                }
                if (!opts)
                    return false;
                if (count(opts) < best) {
                    best = count(opts);
                    from = y;
                    options = opts;
                }
            }
        }
        if (from < 0) {
            // Дозаполняем оставшиеся квоты всеми способами.
            for (int x = 0; x < 24; ++x)
                if (free[x]) {
                    from = x;
                    for (int y = x + 1; y < 24; ++y)
                        if (free[y] && x / 6 != y / 6 && !(adj[x] & (1 << y)) &&
                            !(tight & (linked(x) | linked(y))))
                            options |= 1 << y;
                    break;
                }
            if (from < 0) {
                for (int x = 0; x < 30; ++x)
                    if (!possible(x))
                        return false;
                return true;
            }
        }
        for (int m = options; m; m &= m - 1) {
            int y = first(m);
            Completion next = *this;
            next.join(from, y);
            next.join(y, from);
            if (!next.possible(from) || !next.possible(y))
                continue;
            bool ok = true;
            for (int s = (adj[from] | adj[y]) & outer; s && ok; s &= s - 1)
                ok = next.possible(first(s));
            if (ok && next.search())
                return true;
        }
        return false;
    }
};

struct Search {
    const Catalog& catalog;
    std::array<const Contacts*, 4> chosen{};
    Six degrees{}, loss{};
    long long roots = 0, screened = 0;

    explicit Search(const Catalog& c) : catalog(c) {}

    void finish() {
        ++roots;
        Completion s;
        for (int x : vertices) {
            s.adj[24 + x] = catalog.h[x] << 24;
            s.spare[x] = 3 - loss[x];
            for (int i = 0; i < 4; i++)
                s.adj[24 + x] |= chosen[i]->from_x[x] << (6 * i);
        }
        int doubles = 0, required = 0;
        for (int y = 0; y < 24; ++y) {
            const auto& c = *chosen[y / 6];
            s.adj[y] = (catalog.h[y % 6] << (6 * (y / 6))) | (c.to_x[y % 6] << 24);
            s.free[y] = 3 - count(s.linked(y));
        }
        for (int y = 0; y < 24; ++y) {
            int hits = s.adj[y];
            for (int m = s.adj[y]; m; m &= m - 1)
                hits |= s.adj[first(m)];
            s.need[y] = 63 ^ (hits >> 24);
            // Один свободный конец у y может покрыть две цели в X
            // лишь через вершину с двумя контактами в X. У такой
            // вершины остался один конец, её можно учесть только раз.
            doubles += s.free[y] == 1;
            required += std::max(0, count(s.need[y]) - s.free[y]);
        }
        if (required > doubles)
            return;
        ++screened;
        if (s.search())
            throw std::logic_error("unexpected witness");
    }

    // Остальные слои идут по невозрастанию числа контактов с X.
    // Для последней матрицы известна вся шестёрка сумм строк.
    void visit(int i = 0, int limit = 6, int left = 18) {
        int code = 0;
        if (i == 3)
            for (int v : degrees)
                code = 4 * code + 3 - v;
        for (int e = 3; e <= limit; ++e) {
            if (e + 3 * (3 - i) > left || e * (4 - i) < left)
                continue;
            const auto& candidates =
                i == 3 ? catalog.last[code] : (i == 0 ? catalog.initial[e] : catalog.other[e]);
            for (const auto& item : candidates) {
                bool ok = true;
                for (int x : vertices) {
                    if (degrees[x] + item.degree[x] > 3 || loss[x] + item.loss[x] > 3) {
                        ok = false;
                        break;
                    }
                }
                if (!ok)
                    continue;
                chosen[i] = &item;
                for (int x : vertices) {
                    degrees[x] += item.degree[x];
                    loss[x] += item.loss[x];
                }
                if (i == 3)
                    finish();
                else
                    visit(i + 1, e, left - e);
                for (int x : vertices) {
                    degrees[x] -= item.degree[x];
                    loss[x] -= item.loss[x];
                }
            }
        }
    }
};
}

int main() {
    for (bool bipartite : {true, false}) {
        Catalog catalog(bipartite);
        Search test(catalog);
        test.visit();
        std::cout << (bipartite ? "K3,3" : "prism") << " roots=" << test.roots
                  << " screened=" << test.screened << " solutions=0\n";
        if (test.roots != (bipartite ? 29466 : 4771897) ||
            test.screened != (bipartite ? 4035 : 1007637))
            throw std::logic_error("unexpected search size");
    }
}
