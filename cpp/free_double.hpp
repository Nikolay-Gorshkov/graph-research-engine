#pragma once

#include "free_witness.hpp"

#include <array>
#include <bit>
#include <numeric>

namespace gre::witness {

// Точная копия free_double._cyclic для C=2, NW≤64. Младший бит
// соответствует остатку 0. При равном выигрыше берём меньший шаг.
inline bool cyclic(Graph& g, int n, int k, int w, int l, int m) {
    const int size = n * w;
    if (size < 8 || size > 64 || m < 1 || m > size)
        return false;
    const Word full = ~Word{0} >> (64 - size);
    const auto bit = [](int x) { return Word{1} << x; };
    const auto rotate = [=](Word mask, int d) {
        if (d == 0)
            return mask; // При size=64 нельзя сдвигать вправо на 64.
        return ((mask << d) & full) | (mask >> (size - d));
    };
    int a = 2;
    while ((a + 1) * (a + 1) <= size)
        ++a;
    while (std::gcd(a, size) != 1)
        ++a;

    std::array<int, 33> steps;
    int count = 0;
    steps[count++] = w;
    if (k % 2 || (l > 1 && l % 2 && n % 2))
        steps[count++] = size / 2;
    const bool single = l % 2 && (l == 1 || n % 2 == 0);
    int left[2] = {k / 2 - 1, l / 2};
    bool reserve_last = single && w % 2 == 0;
    if (left[1] && (!single || (w % 2 == 0 && w > 2))) {
        steps[count++] = single ? 2 : 1;
        --left[1];
        reserve_last = false;
    }
    std::array<Word, 33> direct, scaled;
    for (int d = 1; d <= size / 2; ++d) {
        const int ad = d * a % size;
        direct[d] = bit(d) | bit(size - d);
        scaled[d] = bit(ad) | bit(size - ad);
    }
    // s и u хранят S и aS, с нулём. При добавлении симметричной
    // пары ±d новые элементы S+S ровно в (S ∪ {±d}) ± d.
    Word s = 1, u = 1;
    for (int i = 0; i < count; ++i) {
        s |= direct[steps[i]];
        u |= scaled[steps[i]];
    }
    Word two = s;
    for (int i = 0; i < count; ++i)
        two |= rotate(s, steps[i]) | rotate(s, size - steps[i]);
    for (int group = 0; group < 2; ++group) {
        Word pool = 0;
        for (int d = 2; 2 * d < size; ++d)
            if ((d % w != 0) == group && !(s & bit(d)) && !(reserve_last && d == w - 1))
                pool |= bit(d);
        for (int j = 0; j < left[group]; ++j) {
            if (!pool)
                return false;
            int best = -1, chosen = 0;
            Word added = 0;
            for (Word rem = pool; rem; rem &= rem - 1) {
                const int d = std::countr_zero(rem);
                const Word next = s | direct[d];
                const Word extra = rotate(next, d) | rotate(next, size - d);
                const int gain =
                    std::popcount(extra & ~two) + std::popcount((direct[d] | scaled[d]) & ~(s | u));
                if (gain > best) {
                    best = gain;
                    chosen = d;
                    added = extra;
                }
            }
            pool &= ~bit(chosen);
            steps[count++] = chosen;
            two |= added;
            s |= direct[chosen];
            u |= scaled[chosen];
        }
    }

    // Два отдельных 64-битных слова вместо одного длинного числа.
    // Для чередующихся шагов ±1 учитываем чётность исходной вершины.
    const bool alternate = single && (w % 2 || l > 1);
    const int lanes = alternate ? 2 : 1;
    using Masks = std::array<Word, 2>;
    Masks covered{two, two}, image{}, reached{};
    std::array<Masks, 64> cross;
    for (int j = 0; j < lanes; ++j) {
        if (alternate) {
            const Word odd = s & (full / 3 * 2);
            const int d = j ? size - 1 : 1;
            covered[j] |= rotate(s, d) | rotate(odd, size - d);
        }
        for (Word rem = covered[j]; rem; rem &= rem - 1)
            image[j] |= bit(a * std::countr_zero(rem) % size);
        for (int t = 0; t < size; ++t) {
            Word mask = s | u;
            if (alternate)
                mask |= bit(j ? size - a : a) | bit(t % 2 == j ? 1 : size - 1);
            cross[t][j] = rotate(mask, t);
        }
        reached[j] = cross[0][j];
    }
    // Выбор очередного сдвига t. T−T пополняется на ±(t−T)
    // одновременно для обеих копий и обеих чётностей.
    Word positive = 1, negative = 1;
    std::array<int, 64> shifts;
    shifts[0] = 0;
    for (int i = 1; i < m; ++i) {
        int best = -1, chosen = 0;
        Word delta = 0;
        for (Word rem = full & ~positive; rem; rem &= rem - 1) {
            const int t = std::countr_zero(rem);
            const Word diff = rotate(negative, t) | rotate(positive, size - t);
            int gain = 0;
            for (int j = 0; j < lanes; ++j)
                gain += 2 * std::popcount(cross[t][j] & ~reached[j]) +
                        std::popcount(diff & ~image[j]) + std::popcount(diff & ~covered[j]);
            if (gain > best) {
                best = gain;
                chosen = t;
                delta = diff;
            }
        }
        shifts[i] = chosen;
        positive |= bit(chosen);
        negative |= bit(size - chosen);
        for (int j = 0; j < lanes; ++j) {
            covered[j] |= delta;
            image[j] |= delta;
            reached[j] |= cross[chosen][j];
        }
    }

    std::array<int, 64> label;
    for (int x = 0; x < size; ++x)
        label[x] = x % w * n + x / w;
    const auto inside = [&](int x, int y) {
        return g.insert(x, y) && g.insert(size + x, size + y);
    };
    for (int i = 0; i < count; ++i) {
        const int d = steps[i];
        const int end = 2 * d == size ? size / 2 : size;
        for (int x = 0; x < end; ++x)
            if (!inside(label[x], label[(x + d) % size]))
                return false;
    }
    if (single) {
        if (w % 2 || (l > 1 && w > 2)) {
            for (int x = 0; x < size; x += 2)
                if (!inside(label[x], label[x + 1]))
                    return false;
        } else {
            for (int i = 0; i < n; ++i)
                for (int j = i % 2; j < w; j += 2)
                    if (!inside(j * n + i, ((j + 1) % w) * n + i))
                        return false;
        }
    }
    for (int x = 0; x < size; ++x)
        for (int i = 0; i < m; ++i)
            if (!g.insert(label[x], size + label[(a * x + shifts[i]) % size]))
                return false;
    return true;
}

} // namespace gre::witness
