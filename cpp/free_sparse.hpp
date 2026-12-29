/**
 * @file free_sparse.hpp
 * @brief Тот же цилиндр, что в engine/free_sparse.py, сразу в битовой матрице.
 */
#pragma once

#include "free_witness.hpp"

#include <array>
#include <cmath>
#include <numeric>

namespace gre::witness {
inline bool sparse(Graph& g, int n, int k, int w, int l) {
    constexpr int max_order = 128;
    if (n < 4 || w < 2 || w > max_order / n || g.order != n * w || k < 3 || k >= n || (n * k) % 2 ||
        l < 1 || l > n * (w - 1) || (n * w * l) % 2)
        return false;

    const auto unit = [](int a, int m) {
        while (std::gcd(a, m) != 1)
            ++a;
        return a;
    };
    const auto isqrt = [](int x) { return static_cast<int>(std::sqrt(x)); };
    const int period = w - 1, q = l / period, rem = l % period;
    const bool cubic = k == 3 && n >= 10;
    const int multiplier = cubic ? unit(n / 5, n / 2) : 1;
    const int root = isqrt(n), start = root + (q ? root % 2 : 0);
    for (int base = 0; base < g.order; base += n) {
        // Цикл и парные длины хорд. Для N=4 используется только шаг 1.
        for (int i = 0; i < k / 2; ++i) {
            const int step = i == 0 ? 1 : 2 + (start - 3 + i) % ((n - 1) / 2 - 1);
            for (int x = 0; x < n; ++x)
                if (!g.insert(base + x, base + (x + step) % n))
                    return false;
        }
        if (k % 2)
            for (int x = 0; x < n / 2; ++x)
                if (!g.insert(base + x, base + n / 2 + multiplier * x % (n / 2)))
                    return false;
    }

    // Одну локальную пару повторяем по слоям. Для противоположных слоёв
    // достаточно половины оборота. Номера обоих слоёв растут одновременно.
    const auto orbit = [&](int d, int x, int y) {
        const int stop = 2 * d == w ? g.order / 2 : g.order;
        y += d * n;
        for (; x < stop; x += n, y += n) {
            if (y >= g.order)
                y -= g.order;
            if (!g.insert(x, y))
                return false;
        }
        return true;
    };

    if (!q) {
        // Вместо списков _ports храним позиции смещений в одном периоде.
        // Конец номер v по смещению d находится у вершины
        // floor((pos[d] + v * period) / L).
        std::array<int, max_order / 4> pos{};
        const int pairs = period / 2, step = unit(isqrt(w), pairs);
        const bool first = w % 2 == 0 && n * l % period % 2;
        if (w % 2 == 0)
            pos[w / 2] = first ? 0 : period - 1;
        for (int i = 0; i < pairs; ++i) {
            const int d = 1 + step * i % pairs;
            pos[d] = 2 * i + first;
            pos[w - d] = pos[d] + 1;
        }
        for (int d = 1; d <= w / 2; ++d) {
            const int t = (n * l + period - 1 - pos[d]) / period;
            if (!t)
                continue;
            const int h = unit(isqrt(2 * t) + 1, t);
            for (int v = 0; v < t; ++v) {
                const int x = (pos[d] + v * period) / l;
                const int y = (pos[w - d] + (h * v + d * d) % t * period) / l;
                if (!orbit(d, x, y))
                    return false;
            }
        }
        return true;
    }

    const int slope = unit(k == 3 ? isqrt(n / 2) : isqrt(2 * n) + 1, n) % n;
    const int jump = unit(std::max(1, n / (q + 1)), n);
    for (int d = 1; d <= w / 2; ++d) {
        const bool extra = d <= rem / 2 || (2 * d == w && rem % 2);
        const bool half = w % 2 && rem % 2 && d == rem / 2 + 1;
        // Неотрицательные представители (1-q) mod 2 и (-slope) mod n.
        const int shift = half ? 1 - q % 2 : d * d;
        for (int v = 0; v < q + (extra || half); ++v) {
            const int h = n % 2 == 0 && v % 2 ? n - slope : slope;
            const int stride = half && v == q ? 2 : 1;
            for (int x = 0; x < n; x += stride)
                if (!orbit(d, x, (h * x + jump * v + shift) % n))
                    return false;
        }
    }
    return true;
}

// Только для графа, только что построенного sparse. Структурные проверки
// те же, что в checked. Симметрии относятся именно к этой конструкции.
inline int sparse_diameter(Graph& g, int n, int k, int w, int l) {
    for (int i = 0; i < g.order; ++i)
        if (!g.edge(i, (i / n) * n + (i + 1) % n) || !g.copy(i, n, k) || !g.copy(i, g.order, k + l))
            return 0;
    if (k + l == g.order - 1)
        return 1;
    if (2 * (k + l) > g.order - 2)
        return 2;

    // Поворот слоёв на один шаг сохраняет все ориентированные контакты,
    // кроме возможного обращения пары противоположных слоёв. Для чётного
    // W проверяем симметричность единственной матрицы таких контактов.
    int layers = w % 2 ? 1 : w;
    if (w % 2 == 0 && w > 2) {
        const int offset = g.order / 2;
        layers = 1;
        for (int x = 0; x < n; ++x)
            if (g.chunk(x, offset, n) != g.chunk(offset + x, 0, n)) {
                layers = w;
                break;
            }
    }

    // В циркулянтном колесе все сдвиги сохраняют внутренние рёбра.
    // При W=2 и едином наклоне h сдвиги x -> x+a, y -> y+ha
    // сохраняют все паросочетания. В остальных полных переходах при
    // чётном N сдвиг на N/2 коммутирует с каждым нечётным наклоном.
    // В неполном обходе этот сдвиг должен ещё сохранять чётность.
    const bool cyclic = k != 3 || n < 10;
    const bool half = w % 2 && l % 2;
    int positions = n;
    if (cyclic && w == 2 && (l == 1 || n % 2))
        positions = 1;
    else if (cyclic && l >= w - 1 && n % 2 == 0 && (!half || n % 4 == 0))
        positions = n / 2;

    // Для NW>64 здесь ровно два машинных слова. Расширяем сферу как
    // в Graph::eccentricity, но держим оба слова в локальных переменных.
    const auto radius = [&](int start) {
        if (g.order <= 64)
            return g.eccentricity(start, g.order);
        Word a = start < 64 ? Word{1} << start : 0;
        Word b = start < 64 ? 0 : Word{1} << (start - 64);
        Word left = ~a, right = (~Word{0} >> (128 - g.order)) ^ b;
        for (int d = 1;; ++d) {
            Word u = 0, v = 0;
            for (; a; a &= a - 1) {
                const int i = 2 * std::countr_zero(a);
                u |= g.matrix[i];
                v |= g.matrix[i + 1];
            }
            for (; b; b &= b - 1) {
                const int i = 2 * (64 + std::countr_zero(b));
                u |= g.matrix[i];
                v |= g.matrix[i + 1];
            }
            a = u & left;
            b = v & right;
            if (!(a | b))
                return 0;
            left ^= a;
            right ^= b;
            if (!(left | right))
                return d;
        }
    };
    int diameter = 0;
    for (int layer = 0; layer < layers; ++layer) {
        // После первого слоя при W=2 остались только пары внутри второго.
        // Их расстояния ограничены диаметром циркулянта в первом слое.
        if (layer && w == 2 && cyclic && g.eccentricity(0, n) <= diameter)
            break;
        for (int i = 0; i < positions; ++i) {
            const int d = radius(layer * n + i);
            if (!d)
                return 0;
            diameter = std::max(diameter, d);
        }
    }
    return diameter;
}
} // namespace gre::witness
