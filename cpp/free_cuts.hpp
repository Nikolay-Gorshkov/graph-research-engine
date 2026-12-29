#pragma once

// Независимый обход для (N,K,W,L)=(12,3,3,1). Доказательства необходимых
// условий в engine/free_cuts.py. Здесь вместо масок биекций проверяем
// перестановки явно и учитываем размер третьего разреза для каждой тройки.
#include <algorithm>
#include <array>
#include <functional>
#include <bitset>
#include <vector>

namespace gre_free_cuts {
using Mask = unsigned;
constexpr Mask all = (1u << 12) - 1;
using Cuts = std::bitset<462>;
using Half = std::array<int, 6>;

struct Side {
    Mask inside, forced;
    Half vertices;
    Mask allowed[12];
    int isolated, required, vacant, size, need_two;
};

struct Check {
    int wheels = 0, partitions = 0;
    int mate[12]{};
    Mask edge[12]{}, far[12]{}, distant[12]{};
    Cuts across[12][12];
    Mask halves[462]{};
    int count[all + 1]{}, first[all + 1]{};

    Check() {
        Cuts members[12];
        int n = 0;
        for (Mask u = 1; u <= all; ++u) {
            count[u] = 1 + count[u & (u - 1)];
            first[u] = (u & 1) ? 0 : 1 + first[u >> 1];
            if (count[u] == 6 && (u & 1)) {
                halves[n] = u;
                for (Mask t = u; t; t &= t - 1)
                    members[first[t]].set(n);
                ++n;
            }
        }
        for (int i = 0; i < 12; ++i)
            for (int j = 0; j < 12; ++j)
                across[i][j] = members[i] ^ members[j];
    }

    // Одно и то же сравнение партнёров по всем 24 симметриям цикла.
    bool canonical() const {
        for (int origin = 0; origin < 12; ++origin)
            for (int sign : {1, -1})
                for (int i = 0; i < 12; ++i) {
                    int j = (origin + 12 + sign * i) % 12;
                    int image = (12 + sign * (mate[j] - origin)) % 12;
                    if (image < mate[i])
                        return false;
                    if (image > mate[i])
                        break;
                }
        return true;
    }

    // Прообразы соседей образа i должны содержать каждую вершину на
    // расстоянии >3 в той же половине и иметь соседа у каждой вершины
    // на расстоянии >2 в противоположной половине.
    bool valid(const Side& a, const Side& b, const int* to, const int* from) const {
        for (int i : a.vertices) {
            Mask row = edge[to[i]] & b.inside;
            if (row && (a.forced & (1u << i)))
                return false;
            Mask missing = distant[i], outside = far[i] & ~a.inside;
            while (row && (missing || outside)) {
                int j = from[first[row]];
                missing &= ~(1u << j);
                outside &= ~edge[j];
                row &= row - 1;
            }
            if (missing || outside)
                return false;
        }
        return true;
    }

    // Максимум числа различных пар X×Y с путём через данное паросочетание.
    int cover(const Side& a, const Side& b) const {
        int maximum = 0, to[12], from[12];
        Half order = a.vertices;
        // Если внутри первой половины паросочетание, упорядочим
        // исходные вершины по рёбрам. Их образы должны взаимно допускать
        // друг друга в качестве единственного соседа при обратном переходе.
        const bool matching = a.size == 12 && !a.isolated;
        if (matching) {
            Mask available = a.inside;
            for (int i = 0; i < 6; i += 2) {
                int x = first[available], y = first[edge[x] & a.inside];
                order[i] = x;
                order[i + 1] = y;
                available &= ~((1u << x) | (1u << y));
            }
        }
        Half p = b.vertices;
        do {
            if (matching) {
                int i = 0;
                for (; i < 6; i += 2) {
                    int x = p[i], y = p[i + 1];
                    if (!(b.allowed[x] & (1u << y)) || !(b.allowed[y] & (1u << x)))
                        break;
                }
                if (i < 6) {
                    // Один и тот же запрет для всех продолжений префикса.
                    std::sort(p.begin() + i + 2, p.end(), std::greater<int>());
                    continue;
                }
            }
            for (int i = 0; i < 6; ++i) {
                to[order[i]] = p[i];
                from[p[i]] = order[i];
            }
            if (!valid(a, b, to, from) || !valid(b, a, from, to))
                continue;
            int pairs = 0;
            for (Mask x = all ^ a.inside; x; x &= x - 1) {
                Mask seen = 0;
                for (Mask u = edge[first[x]] & a.inside; u; u &= u - 1)
                    seen |= edge[to[first[u]]];
                pairs += count[seen & ~b.inside];
            }
            maximum = std::max(maximum, pairs);
        } while (std::next_permutation(p.begin(), p.end()));
        return maximum;
    }

    // d — степень вершины за разрезом. Каждая единица в d требует
    // тройку у партнёра. До сравнения с 36 оцениваем сумму d_i d_j
    // сверху, как в _active. Отрицательный ответ — несовместимые половины.
    static int bound(const Side& a, const Side& b) {
        if (a.required > b.isolated || b.isolated > a.vacant || b.required > a.isolated ||
            a.isolated > b.vacant)
            return -1;
        int x = 12 + a.isolated - a.size;
        int y = 12 + b.isolated - b.size;
        if (a.need_two > y || b.need_two > x)
            return -1;
        return 2 * (a.size + b.size) - 24 - x - y + std::min(a.isolated - y, b.isolated - x);
    }

    bool exclude(const std::vector<Side>& s) const {
        const int n = static_cast<int>(s.size());
        std::vector<int> scores(n * n, -1);
        auto exact = [&](int a, int b) {
            int& value = scores[a * n + b];
            if (value < 0)
                value = scores[b * n + a] = cover(s[a], s[b]);
            return value;
        };
        // Парные индексы i и i^1 — две половины одного разреза.
        // Можно повторять разрезы. Все ориентации присутствуют.
        for (int a = 0; a < n; ++a) {
            int b = a ^ 1;
            for (int c = 0; c < n; ++c) {
                int d = c ^ 1;
                int ac = bound(s[a], s[c]);
                if (ac < 18)
                    continue; // третий разрез содержит не более 18 рёбер
                for (int e = 0; e < n; ++e) {
                    int f = e ^ 1;
                    if (ac + s[e].size < 36 || bound(s[b], s[e]) + s[c].size < 36 ||
                        bound(s[d], s[f]) + s[a].size < 36)
                        continue;
                    if (exact(a, c) + s[e].size >= 36 && exact(b, e) + s[c].size >= 36 &&
                        exact(d, f) + s[a].size >= 36)
                        return false;
                }
            }
        }
        return true;
    }

    bool wheel() {
        ++wheels;
        Cuts candidates, single[12], forced[12];
        candidates.set();
        for (int i = 0; i < 12; ++i) {
            int a = (i + 11) % 12, b = (i + 1) % 12, c = mate[i];
            edge[i] = (1u << a) | (1u << b) | (1u << c);
            const auto& row = across[i];
            auto some = row[a] | row[b] | row[c];
            candidates &= some;
            single[i] = some & ~((row[a] & row[b]) | (row[a] & row[c]) | (row[b] & row[c]));
        }
        for (int i = 0; i < 12; ++i) {
            far[i] = all ^ edge[i];
            forced[i] = single[i];
            for (Mask t = edge[i]; t; t &= t - 1) {
                int j = first[t];
                far[i] &= ~edge[j];
                forced[i] |= single[j] & across[i][j];
            }
        }
        for (int i = 0; i < 12; ++i) {
            distant[i] = far[i];
            for (Mask t = edge[i]; t; t &= t - 1)
                distant[i] &= far[first[t]];
            for (Mask t = far[i]; t; t &= t - 1) {
                const auto& split = across[i][first[t]];
                if (distant[i] & (1u << first[t]))
                    candidates &= ~split;
                candidates &= ~(forced[i] & split);
            }
            if (distant[i])
                candidates &= ~forced[i];
        }
        std::vector<Side> sides;
        sides.reserve(2 * candidates.count());
        for (int k = 0; k < 462; ++k) {
            if (!candidates[k])
                continue;
            ++partitions;
            for (Mask u : {halves[k], all ^ halves[k]}) {
                Side h{};
                h.inside = u;
                int pos = 0;
                for (Mask t = u; t; t &= t - 1) {
                    int i = first[t];
                    h.vertices[pos++] = i;
                    h.isolated += !(edge[i] & u);
                    h.vacant += !distant[i] && !(far[i] & ~u);
                    h.size += count[edge[i] & ~u];
                    // Единственный сосед образа должен отвечать всем
                    // требованиям одновременно. Проверяем возможные прообразы.
                    Mask allowed = distant[i] ? distant[i] : u;
                    if (count[distant[i]] > 1)
                        allowed = 0;
                    for (Mask t2 = far[i] & ~u; t2; t2 &= t2 - 1)
                        allowed &= edge[first[t2]];
                    h.need_two += !allowed;
                    h.allowed[i] = allowed;
                    if (forced[i][k]) {
                        h.forced |= 1u << i;
                        ++h.required;
                    }
                }
                sides.push_back(h);
            }
        }
        return exclude(sides);
    }

    bool visit(Mask left) {
        if (!left)
            return !canonical() || wheel();
        int i = first[left];
        left ^= 1u << i;
        Mask options = left & ~(1u << ((i + 1) % 12)) & ~(1u << ((i + 11) % 12));
        for (Mask t = options; t; t &= t - 1) {
            int j = first[t];
            mate[i] = j;
            mate[j] = i;
            if (!visit(left ^ (1u << j)))
                return false;
        }
        return true;
    }
};
} // namespace gre_free_cuts

inline bool free_cuts_verified() {
    gre_free_cuts::Check proof;
    return proof.visit(gre_free_cuts::all) && proof.wheels == 196 && proof.partitions == 1216;
}
