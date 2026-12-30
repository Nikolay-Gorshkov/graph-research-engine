/*
 * Конечное доказательство D > 2 для (N,K,W,L)=(6,3,5,3).
 * Один обход используют GRE и самостоятельная проверка research/check_repeats.cpp.
 *
 * Дополнение кубического колеса на шести вершинах имеет степень два,
 * то есть это две тройки либо цикл на шести вершинах. Поэтому проверяем
 * K3,3 и треугольную призму. Ограничение на заранее заданный цикл можно
 * отбросить: после выбора основания важна только его смежность.
 *
 * Из вершины в 6-регулярном графе есть 1+6+30=37 маршрутов длины ≤2
 * без немедленного возвращения. Для диаметра два допустимо не более
 * 7 повторов конечных вершин. В собственном слое 1+3+6=10 маршрутов
 * покрывают все 6 вершин, так что 4 повтора уже израсходованы.
 * Остальные повторы никогда не исчезают при добавлении рёбер.
 */
#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <chrono>
#include <vector>

namespace gre::repeats {

struct Timeout {};
struct Budget {
    using Clock = std::chrono::steady_clock;
    const double limit;
    const Clock::time_point start = Clock::now();
    unsigned ticks = 0;

    bool expired() const {
        return !(std::chrono::duration<double>(Clock::now() - start).count() < limit);
    }
    void poll() {
        if ((++ticks & 1023u) == 0 && expired())
            throw Timeout{};
    }
};

using Six = std::array<int, 6>;
using Four = std::array<int, 4>;
constexpr int side = 24, all = (1 << 30) - 1, outside = (1 << side) - 1;
inline int count(int bits) {
    return __builtin_popcount(static_cast<unsigned>(bits));
}
inline int pop(int& bits) {
    int i = __builtin_ctz(static_cast<unsigned>(bits));
    bits &= bits - 1;
    return i;
}

// Четыре остальных слоя имеют номера 0..23, центральный слой A — 24..29.
struct Block {
    Six rows{}, columns{}, loss{};
};

struct Partial {
    int g[30], degree[30], ball[30], spare[30], allowed[24], open = 0;

    // g, ball содержат маски смежности и замкнутого шара радиуса два.
    // 1 + сумма степеней соседей даёт число уже имеющихся маршрутов.
    bool init(const Six& h, const Block* const selected[4]) {
        for (int i = 0; i < 30; ++i) {
            g[i] = h[i % 6] << (i / 6 * 6);
            if (i < side)
                g[i] |= selected[i / 6]->columns[i % 6] << side;
            else
                for (int k = 0; k < 4; ++k)
                    g[i] |= selected[k]->rows[i - side] << (6 * k);
            degree[i] = count(g[i]);
            if (degree[i] < 6)
                open |= 1 << i;
        }
        for (int i = 0; i < 30; ++i) {
            int m = g[i], paths = 1;
            ball[i] = m | (1 << i);
            while (m) {
                int j = pop(m);
                paths += degree[j];
                ball[i] |= g[j];
            }
            spare[i] = 7 - (paths - count(ball[i]));
            if (spare[i] < 0)
                return false;
        }
        // Если резерв x из A исчерпан, ни один сосед x не может
        // получить новое ребро к уже достигнутой из x вершине.
        for (int i = 0; i < side; ++i) {
            allowed[i] = outside ^ (63 << (6 * (i / 6)));
            int m = g[i] & ~outside;
            while (m) {
                int x = pop(m);
                if (!spare[x])
                    allowed[i] &= ~ball[x];
            }
        }
        // Дополнительное необходимое условие. Все оставшиеся цели
        // y в слое A из i достижимы только через будущих соседей i.
        // Один сосед может покрыть лишь те из них, с которыми уже смежен.
        for (int i = 0; i < side; ++i) {
            int need = all & ~outside & ~ball[i];
            int options = allowed[i], cover = 0, best = 0;
            while (options) {
                int j = pop(options);
                if (!(allowed[j] >> i & 1))
                    continue;
                int added = need & g[j];
                cover |= added;
                best = std::max(best, count(added));
            }
            if (cover != need || best * (6 - degree[i]) < count(need))
                return false;
        }
        return true;
    }

    bool add(int a, int b) {
        const int aa = 1 << a, bb = 1 << b;
        // Из a добавляются ровно b и его прежние соседи, по одному пути.
        spare[a] -= count(ball[a] & (g[b] | bb));
        spare[b] -= count(ball[b] & (g[a] | aa));
        if (spare[a] < 0 || spare[b] < 0)
            return false;
        ball[a] |= g[b] | bb;
        ball[b] |= g[a] | aa;
        // Из прежних соседей a добавляется путь в b и наоборот.
        for (int end : {a, b}) {
            int m = g[end], to = end == a ? bb : aa;
            while (m) {
                int i = pop(m);
                if ((ball[i] & to) && --spare[i] < 0)
                    return false;
                ball[i] |= to;
            }
        }
        if (++degree[a] == 6)
            open ^= aa;
        if (++degree[b] == 6)
            open ^= bb;
        g[a] |= bb;
        g[b] |= aa;
        return true;
    }

    // Из A выходят уже все рёбра. До отсутствующей цели y из x можно
    // добраться только добавлением ребра y–v к существующему соседу v
    // вершины x. Пробуем все варианты для одной пары, выбранной по числу
    // возможностей. Любое полное решение сохранилось бы в одной ветви.
    bool possible(Budget& budget) const {
        budget.poll();
        int best = 4, vertex = -1, choices = 0;
        for (int x = side; x < 30; ++x) {
            int missing = all ^ ball[x];
            while (missing) {
                int y = pop(missing);
                if (degree[y] == 6)
                    return false;
                int mask = g[x] & open & allowed[y];
                int n = count(mask);
                if (!n)
                    return false;
                if (n < best) {
                    best = n;
                    vertex = y;
                    choices = mask;
                }
            }
        }
        // Для отрицательного результата достаточно исключить даже
        // покрытие пар с концом в A. Иначе данный тест ничего не доказывает.
        if (vertex < 0)
            return true;
        while (choices) {
            int v = pop(choices);
            if (!(allowed[v] >> vertex & 1))
                continue;
            Partial next = *this;
            if (next.add(vertex, v) && next.possible(budget))
                return true;
        }
        return false;
    }
};

struct Proof {
    Budget& budget;
    explicit Proof(Budget& remaining) : budget(remaining) {}
    Six h{}, q[729]{};
    bool valid[729]{};
    std::vector<Six> sym;
    std::vector<int> profiles, images[729], subsets[3];
    std::vector<Block> blocks[729];
    const Block* selected[4]{};
    long long roots = 0;
    int types = 0;

    // Вектор q содержит числа соседей шести вершин одного слоя в другом.
    // Три соседа дали бы 3*4 маршрутов на 6 мест (лишних 6 > 3).
    // Два дают 8, тогда от соседей своей вершины можно добавить максимум
    // один маршрут. Иначе дополнительные повторы превысили бы разрешённые 3.
    bool profile_ok(const Six& p) const {
        for (int i = 0; i < 6; ++i)
            if (p[i] == 2) {
                int m = h[i], total = 0;
                while (m)
                    total += p[pop(m)];
                if (total > 1)
                    return false;
            }
        return true;
    }
    static int encode(const Six& v) {
        int result = 0;
        for (int i = 5; i >= 0; --i)
            result = 3 * result + v[i];
        return result;
    }
    static Six image(const Six& v, const Six& perm) {
        Six result;
        for (int i = 0; i < 6; ++i)
            result[i] = v[perm[i]];
        return result;
    }
    void prepare(bool prism) {
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) {
                bool link = prism ? (i / 3 == j / 3 || i % 3 == j % 3) : (i / 3 != j / 3);
                if (i != j && link)
                    h[i] |= 1 << j;
            }
        Six p = {0, 1, 2, 3, 4, 5};
        do {
            bool ok = true;
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 6; ++j)
                    if ((h[i] >> j & 1) != (h[p[i]] >> p[j] & 1))
                        ok = false;
            if (ok)
                sym.push_back(p);
        } while (std::next_permutation(p.begin(), p.end()));
        for (int i = 0; i < 64; ++i)
            if (count(i) <= 2)
                subsets[count(i)].push_back(i);
        for (int id = 0; id < 729; ++id) {
            int x = id;
            for (auto& v : q[id]) {
                v = x % 3;
                x /= 3;
            }
            if (!profile_ok(q[id]))
                continue;
            valid[id] = true;
            profiles.push_back(id);
            for (const auto& perm : sym)
                images[id].push_back(encode(image(q[id], perm)));
            generate(id, 0, {});
        }
    }
    // Число дополнительных повторов для каждой вершины первого слоя.
    // Два внешних ребра через один и тот же второй слой возвращают в уже
    // покрытую вершину. Переход с внутренним шагом или без него приводит
    // во второй слой. Здесь считаем число путей минус число разных целей.
    bool repeats(const Six& rows, const Six& columns, Six& loss) const {
        for (int i = 0; i < 6; ++i) {
            int m = rows[i], seen = m, paths = count(m);
            while (m) {
                int j = pop(m);
                seen |= h[j];
                paths += 3 + count(columns[j]) - 1;
            }
            m = h[i];
            while (m) {
                int j = pop(m);
                seen |= rows[j];
                paths += count(rows[j]);
            }
            loss[i] = paths - count(seen);
            if (loss[i] > 3)
                return false;
        }
        return true;
    }

    // Перебор всех матриц A–B заданных сумм строк. Нумерацию B можно
    // изменить любым автоморфизмом основания, независимо от других слоёв.
    void generate(int id, int i, Block b) {
        budget.poll();
        if (i < 6) {
            for (int m : subsets[q[id][i]]) {
                Block next = b;
                next.rows[i] = m;
                bool ok = true;
                while (m) {
                    int j = pop(m);
                    next.columns[j] |= 1 << i;
                    if (count(next.columns[j]) > 2)
                        ok = false;
                }
                if (ok)
                    generate(id, i + 1, next);
            }
            return;
        }
        for (const auto& perm : sym)
            if (image(b.columns, perm) < b.columns)
                return;
        Six tmp;
        if (repeats(b.rows, b.columns, b.loss) && repeats(b.columns, b.rows, tmp))
            blocks[id].push_back(b);
    }

    bool combine(const Four& order, int index, Six used) {
        if (index == 4) {
            ++roots;
            Partial graph;
            return graph.init(h, selected) && graph.possible(budget);
        }
        // Суммируем повторы по четырём разным слоям. Повторные возвраты
        // в собственный слой всегда считаются по одному за каждый путь.
        for (const Block& b : blocks[order[index]]) {
            budget.poll();
            Six next = used;
            bool ok = true;
            for (int i = 0; i < 6; ++i)
                if ((next[i] += b.loss[i]) > 3) {
                    ok = false;
                    break;
                }
            if (!ok)
                continue;
            selected[index] = &b;
            if (combine(order, index + 1, next))
                return true;
        }
        return false;
    }

    bool possible() {
        // Любые четыре профиля можно упорядочить переименованием слоёв.
        // Четвёртый определён, поскольку каждая вершина имеет квоту три.
        for (int a : profiles)
            for (int b : profiles)
                if (a <= b)
                    for (int c : profiles)
                        if (b <= c) {
                            budget.poll();
                            Six rest;
                            bool ok = true;
                            for (int i = 0; i < 6; ++i) {
                                int x = 3 - q[a][i] - q[b][i] - q[c][i];
                                if (x < 0 || x > 2) {
                                    ok = false;
                                    break;
                                }
                                rest[i] = x;
                            }
                            if (!ok)
                                continue;
                            int d = encode(rest);
                            if (d < c || !valid[d])
                                continue;
                            Four order = {a, b, c, d};
                            for (size_t t = 0; t < sym.size(); ++t) {
                                Four alt;
                                for (int j = 0; j < 4; ++j)
                                    alt[j] = images[order[j]][t];
                                std::sort(alt.begin(), alt.end());
                                if (alt < order) {
                                    ok = false;
                                    break;
                                }
                            }
                            if (!ok)
                                continue;
                            ++types;
                            std::sort(order.begin(), order.end(), [&](int i, int j) {
                                return blocks[i].size() < blocks[j].size();
                            });
                            if (combine(order, 0, {}))
                                return true;
                        }
        return false;
    }
};

// Истина допустима лишь после исключения обеих форм колеса.
// Нехватка времени или выживший кандидат не доказывают запрет.
inline bool verified(double seconds) {
    Budget budget{seconds};
    try {
        for (bool prism : {false, true}) {
            if (budget.expired())
                return false;
            Proof proof(budget);
            proof.prepare(prism);
            if (proof.possible())
                return false;
        }
    } catch (const Timeout&) {
        return false;
    }
    return !budget.expired();
}
} // namespace gre::repeats
