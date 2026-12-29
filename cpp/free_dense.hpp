#pragma once

#include <algorithm>
#include <bit>
#include <utility>
#include <vector>

#include "free_witness.hpp"

namespace gre::witness {

// Метки в Z_n. Колесо задают суммы концов из B. При двух слоях переходы
// x→x+j дают суммы B±j на пути в другой слой. При w≥3 переходы — отражения
// x→a−x с a из A_ij=A_ji и A_ii=B. Через слой h тогда получаются разности
// A_ih−A_jh. Каждую метку выбираем по приросту покрытия один раз.
inline bool dense(Graph& g, int n, int k, int w, int l, int* certified = nullptr) {
    if (certified)
        *certified = 0;
    if (n < 4 || n > 63 || w < 2 || w > 16 || k < 3 || k >= n || 2 * k >= n - 1 || l < w - 1 ||
        l >= n * (w - 1) || g.order != n * w || (n * k) % 2 || (n * w * l) % 2)
        return false;
    const int m = n / 2, q = l / (w - 1), r = l % (w - 1);
    auto bit = [](int x) { return Word{1} << x; };
    const Word all = bit(n) - 1;
    auto rot = [&](Word a, int x) { return ((a << x) & all) | (a >> (n - x)); };
    struct Labels {
        Word pos = 0, neg = 0;
    };
    Labels a[16][16];
    auto add = [&](Labels& set, int x) {
        set.pos |= bit(x);
        set.neg |= bit((n - x) % n);
    };
    auto diff = [&](Labels u, Labels v) {
        Word out = 0;
        for (Word z = u.pos; z; z &= z - 1)
            out |= rot(v.neg, std::countr_zero(z));
        return out;
    };
    auto both = [&](Labels set, int x) { return rot(set.pos, n - x) | rot(set.neg, x); };
    auto coverage = [&](int i, int j) {
        Word out = 0;
        for (int h = 0; h < w; ++h)
            out |= diff(a[i][h], a[j][h]);
        return out;
    };
    auto best = [](Word free, auto score) {
        int x = -1, top = -1;
        for (; free; free &= free - 1) {
            const int pos = std::countr_zero(free);
            const int value = score(pos);
            if (value > top) {
                top = value;
                x = pos;
            }
        }
        return x;
    };

    // Для чётного n чётная сумма x имеет две петли у антиподов.
    // Для нечётного n у двух последовательных сумм по одной петле.
    // Сумму нового ребра между их концами исключаем из дальнейшего выбора.
    std::vector<std::pair<int, int>> repair;
    Labels& b = a[0][0];
    Word forbidden = 0;
    auto put = [&](int x) {
        add(b, x);
        if (n % 2) {
            add(b, (x + 1) % n);
            forbidden |= bit((x + m + 1) % n);
            repair.emplace_back((x * (m + 1)) % n, ((x + 1) * (m + 1)) % n);
        } else {
            if (x % 2 == 0)
                repair.emplace_back(x / 2, x / 2 + m);
            if (x % 2 == 0 || m % 2)
                forbidden |= bit((x + m) % n);
        }
        for (int i = 1; i < w; ++i)
            a[i][i] = b;
    };
    if (n % 2)
        put(0);
    else {
        put(1);
        put(3);
    }

    auto grow_wheel = [&]() {
        Word own = w == 2 ? coverage(0, 0) : diff(b, b);
        Word mixed[16][16];
        for (int i = 0; i < w; ++i)
            for (int j = i + 1; j < w; ++j) {
                Labels t = a[i][j];
                if (w == 2)
                    t.neg |= t.pos;
                mixed[i][j] = diff(b, t) | (w == 2 ? 0 : diff(t, b));
            }
        Word free = all & ~(b.pos | forbidden);
        if (n % 2)
            free &= rot(free, n - 1) & ~rot(b.pos, m);
        const int chosen = best(free, [&](int x) {
            Word more = both(b, x);
            if (n % 2)
                more |= both(b, (x + 1) % n) | bit(1) | bit(n - 1);
            int gain = std::popcount(more & ~own) * (w == 2 ? 1 : w);
            for (int i = 0; i < w; ++i)
                for (int j = i + 1; j < w; ++j) {
                    const Labels t = a[i][j];
                    if (!t.pos)
                        continue;
                    Word extra = w == 2 ? rot(t.pos | t.neg, x) : both(t, x);
                    if (n % 2)
                        extra |= w == 2 ? rot(t.pos | t.neg, (x + 1) % n) : both(t, (x + 1) % n);
                    gain += std::popcount(extra & ~mixed[i][j]);
                }
            return gain;
        });
        if (chosen < 0)
            return false;
        put(chosen);
        return true;
    };
    auto grow_pair = [&](int i, int j, int dist) {
        Labels& t = a[i][j];
        const Word left = coverage(i, i), right = coverage(j, j);
        Word across = coverage(i, j);
        if (w == 2) {
            Labels shifts = t;
            shifts.neg |= shifts.pos;
            across = diff(b, shifts);
        }
        Word via_i[16], via_j[16];
        for (int h = 0; h < w; ++h) {
            if (h == i || h == j)
                continue;
            via_i[h] = coverage(h, i);
            via_j[h] = coverage(h, j);
        }
        Word free = all & ~t.pos;
        if (w % 2 && r % 2 && dist == r / 2 + 1)
            free &= ~bit(n - 1);
        const int chosen = best(free, [&](int x) {
            const Word back = both(t, x);
            int gain = std::popcount(back & ~left);
            if (w == 2)
                return gain + std::popcount((rot(b.pos, x) | rot(b.pos, n - x)) & ~across);
            gain += std::popcount(back & ~right) + std::popcount(both(b, x) & ~across);
            for (int h = 0; h < w; ++h) {
                if (h == i || h == j)
                    continue;
                gain += std::popcount(rot(a[h][j].pos, n - x) & ~via_i[h]);
                gain += std::popcount(rot(a[h][i].pos, n - x) & ~via_j[h]);
            }
            return gain;
        });
        if (chosen < 0)
            return false;
        add(t, chosen);
        a[j][i] = t;
        return true;
    };

    // Распределяем остаток r по циклическим расстояниям слоёв.
    for (int step = 0; step <= q; ++step) {
        const int rounds = w == 2 ? 4 * step : 2 * step + 1;
        while (std::popcount(b.pos) < k &&
               (step == q || 2 * std::popcount(b.pos) * q < rounds * k + (w > 2)))
            if (!grow_wheel())
                return false;
        for (int i = 0; i < w; ++i)
            for (int j = i + 1; j < w; ++j) {
                const int d = std::min(j - i, w + i - j);
                if (step < q || d <= r / 2 || (r % 2 && 2 * d == w))
                    if (!grow_pair(i, j, d))
                        return false;
            }
    }

    if (certified) {
        // Для пары слоёв covered задаёт все гарантированные разности,
        // а при w=2 между слоями — суммы, достижимые двумя шагами.
        // Удалённая петля — это пропуск одного шага. Если не хватает
        // менее k остатков, ещё один шаг по любой из k сумм колеса
        // доводит покрытие до полного (принцип Дирихле).
        bool two = true, three = true, gap = false;
        const int factor = n % 2 ? 1 : 2;
        for (int i = 0; i < w; ++i) {
            for (int j = i; j < w; ++j) {
                Word covered = coverage(i, j);
                if (w == 2 && i != j) {
                    Labels shifts = a[i][j];
                    shifts.neg |= shifts.pos;
                    covered = diff(b, shifts);
                }
                if (covered == all)
                    continue;
                two = false;
                if (std::popcount(covered) <= n - k)
                    three = false;
                // При отсутствии дополнительных полуотражений остаются
                // лишь прямые рёбра и замены петель. Фиксированный пропуск
                // соответствует n упорядоченным парам. Каждая прямая метка
                // закрывает ≤gcd(2,n) таких пар по уравнению 2x = const.
                // Путь с заменой петли имеет один из концов на ребре
                // repair, таких пар ≤2·2·|repair|.
                const int direct = std::popcount(a[i][j].pos);
                if (!(w % 2 && r % 2) && factor * direct + 4 * static_cast<int>(repair.size()) < n)
                    gap = true;
            }
        }
        if (two || (three && gap)) {
            *certified = two ? 2 : 3;
            return true;
        }
    }

    // Суммы 1,3 дают цикл 0,1,2,−1,4,−3,... при чётном n.
    // При нечётном путь 0,1,−1,2,−2,... замыкает первая замена петли.
    int pos[64];
    for (int i = 0; i < n; ++i) {
        const int x = n % 2 ? (i % 2 ? (i + 1) / 2 : -i / 2) : (i % 2 ? 2 - i : i);
        pos[(x + n) % n] = i;
    }
    for (int i = 0; i < w; ++i) {
        for (auto [x, y] : repair)
            if (!g.insert(i * n + pos[x], i * n + pos[y]))
                return false;
        for (int j = i; j < w; ++j)
            for (Word z = a[i][j].pos; z; z &= z - 1) {
                const int value = std::countr_zero(z);
                for (int x = 0; x < n; ++x) {
                    const int y = (value + (w == 2 && i != j ? x : n - x)) % n;
                    if ((i != j || x < y) && !g.insert(i * n + pos[x], j * n + pos[y]))
                        return false;
                }
            }
        // При нечётных W,r число N чётно. Отражение N−1−x переводит
        // чётные начала в нечётные концы на следующем расстоянии.
        if (w % 2 && r % 2) {
            const int j = (i + r / 2 + 1) % w;
            for (int x = 0; x < n; x += 2)
                if (!g.insert(i * n + pos[x], j * n + pos[n - 1 - x]))
                    return false;
        }
    }
    return true;
}

} // namespace gre::witness
