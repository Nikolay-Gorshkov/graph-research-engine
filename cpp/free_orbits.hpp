/** Покрытие двумя орбитами. Математическое описание в engine/free_orbits.py. */
#pragma once
#include "free_witness.hpp"
#include <numeric>

namespace gre::witness {
struct Orbit {
    int h;
    Word full;
    Word a = 1, b = 1, j = 0, neg = 0, aa = 1, bb = 1, jj = 0, cross = 0;
    explicit Orbit(int half) : h(half), full(~Word{0} >> (64 - half)) {}
    static Word bit(int t) {
        return Word{1} << t;
    }
    static int gain(Word added, Word old) {
        return std::popcount(added & ~old);
    }
    Word rot(Word row, int t) const {
        return t == 0 ? row : ((row << t) & full) | (row >> (h - t));
    }
    Word pair(Word row, int t) const {
        return rot(row, t) | rot(row, h - t);
    }
    void add(int t) {
        cross |= rot(a | b, t);
        jj |= rot(neg, t) | rot(j, (h - t) % h) | 1;
        j |= bit(t);
        neg |= bit((h - t) % h);
    }
    std::pair<int, int> pick(Word slots, Word row, Word covered, Word image) const {
        int best = -1, x = 0;
        for (Word u = slots & ~row; u; u &= u - 1) {
            int t = std::countr_zero(u);
            int score = gain(pair(row | pair(1, t), t), covered | jj) + 2 * gain(pair(j, t), image);
            if (score > best) {
                best = score;
                x = t;
            }
        }
        return {x, best};
    }
    int extend(Word pool, int left) {
        int score = -1, shift = -1;
        Word opposite = (h % 2 == 0 ? bit(h / 2) : 0);
        const int singles = std::popcount(pool & ~j) + bool(opposite & pool & ~a);
        const bool reserve = left % 2 == 0 && singles == 1;
        for (Word u = reserve ? 0 : pool & ~j; u; u &= u - 1) {
            int t = std::countr_zero(u);
            Word delta = rot(neg, t) | rot(j, h - t);
            int value =
                2 * gain(rot(a | b, t), cross) + gain(delta, aa | jj) + gain(delta, bb | jj);
            if (value > score) {
                score = value;
                shift = t;
            }
        }
        int sa = 0, sb = 0, cost = 0;
        Word options = pool & (bit(h / 2 + 1) - 1);
        for (int width = 1; width <= 2 && width <= left; ++width) {
            if (width == 1 && reserve)
                continue;
            Word slots = options & (width == 1 ? opposite : ~opposite);
            if (!slots)
                continue;
            auto [x, first] = pick(slots, a, aa, cross);
            if (!x)
                continue;
            auto [y, second] = pick(slots, b, bb, cross | pair(j, x));
            if (y && first + second > score * width) {
                sa = x;
                sb = y;
                cost = width;
                score = (first + second) / width;
            }
        }
        if (cost) {
            a |= pair(1, sa);
            b |= pair(1, sb);
            aa |= pair(a, sa);
            bb |= pair(b, sb);
            cross |= pair(j, sa) | pair(j, sb);
            return cost;
        }
        if (shift < 0)
            return 0;
        add(shift);
        return 1;
    }
};

inline int orbit_diameter(int n, int k, int w, int l, int c, int m) {
    if (n % 2 || n * w * c > 128)
        return 0;
    int h = n * w * c / 2;
    Orbit s(h);
    s.add(0);
    s.add(h - w * c);
    int target[3] = {k, l, m}, left[3] = {k - 2, l, m};
    Word pool[3] = {};
    for (int t = 1; t < h; ++t)
        pool[t % c ? 2 : (t % (w * c) ? 1 : 0)] |= s.bit(t);
    while (true) {
        int g = -1;
        for (int i = 0; i < 3; ++i)
            if (left[i] > 0 && (g < 0 || left[i] * target[g] > left[g] * target[i]))
                g = i;
        if (g < 0)
            break;
        int cost = s.extend(pool[g], left[g]);
        if (!cost)
            return 0;
        left[g] -= cost;
    }
    // Переход по нулевому сдвигу J меняет долю. С ним внутри
    // цилиндра доступны все целые комбинации шагов, кратных C.
    int period = h;
    for (Word r = (s.a | s.b | s.j) & (pool[0] | pool[1]); r; r &= r - 1)
        period = std::gcd(period, std::countr_zero(r));
    if (period != c)
        return 0;
    for (int i = 0; i < 3; ++i) {
        const int shared = std::popcount(s.j & pool[i]) + (i == 0);
        if (shared + std::popcount(s.a & pool[i]) != target[i] ||
            shared + std::popcount(s.b & pool[i]) != target[i])
            return 0;
    }
    if (k + l + m == 2 * h - 1)
        return 1;
    // Перевод координат на одинаковый сдвиг — автоморфизм.
    // Достаточно трёх множеств расстояний AA, BB и AB. Множество
    // BA получается отражением AB, т.к. граф неориентирован.
    Word x = s.aa | s.jj, y = s.bb | s.jj, z = s.cross;
    auto expand = [&](Word ball, Word steps) {
        Word row = 0;
        for (; steps; steps &= steps - 1)
            row |= s.rot(ball, std::countr_zero(steps));
        return row;
    };
    for (int d = 2;; ++d) {
        if ((x & y & z) == s.full)
            return d;
        Word nx = expand(x, s.a) | expand(z, s.neg);
        Word ny = expand(y, s.b) | expand(z, s.neg);
        Word nz = expand(x, s.j) | expand(z, s.b);
        if (nx == x && ny == y && nz == z)
            return 0;
        x = nx;
        y = ny;
        z = nz;
    }
}
} // namespace gre::witness
