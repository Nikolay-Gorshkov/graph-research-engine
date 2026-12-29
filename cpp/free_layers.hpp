/**
 * @file free_layers.hpp
 * @brief Тот же граф, что в engine/free_layers.py, без списков концов.
 */
#pragma once

#include "free_witness.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <numeric>

namespace gre::witness {

// Вызывается для пустого графа. При отказе частичный результат отбрасывается.
inline bool layers(Graph& g, int n, int k, int w, int l) {
    if (w < 2 || n * w > 128)
        return false;
    const int period = w - 1;
    const bool sparse = l < period;
    const bool local = sparse && l * (2 * k + l) >= n * period;
    const int q = l / period;
    const int multiplier = n % 13 ? 13 : 3;
    const bool affine =
        l % period == 0 && n % 12 != 0 && 5 * q <= n && std::gcd(n, multiplier) == 1;
    const int stride = affine ? 12 : local ? 1 : std::max(2, n / (sparse ? k : k / 2 + 1));

    // N ≤ 64, поэтому все пары ±step помещаются в одно слово.
    Word steps = Word{1} << 1;
    for (int i = 1; i < k / 2; ++i) {
        const int x = (1 + i / 2) * (i % 2 ? stride : 1) % n;
        const int step = std::min(x, n - x);
        if (step && 2 * step < n)
            steps |= Word{1} << step;
    }
    for (int i = 2; std::popcount(steps) < k / 2; ++i)
        steps |= Word{1} << i;
    for (int base = 0; base < n * w; base += n) {
        for (Word bits = steps; bits; bits &= bits - 1) {
            const int step = std::countr_zero(bits);
            for (int x = 0; x < n; ++x)
                if (!g.insert(base + x, base + (x + step) % n))
                    return false;
        }
        if (k % 2)
            for (int x = 0; x < n / 2; ++x)
                if (!g.insert(base + x, base + x + n / 2))
                    return false;
    }

    // В периоде направлений d и −d идут рядом. Антипод при чётном W
    // стоит первым для нечётного остатка NL, последним иначе.
    const int first = n * l % period % 2;
    for (int d = 1; d <= w / 2; ++d) {
        const bool opposite = 2 * d == w;
        const int left = opposite ? (first ? 0 : period - 1) : first + 2 * (d - 1);
        const int right = opposite ? left : left + 1;
        const int m = (n * l + period - 1 - left) / period;
        if (!m)
            continue;
        const int width = local ? int(std::sqrt(m)) : (int(std::sqrt(4 * m)) + 1) / 2;
        const int offset = sparse ? (local ? 0 : m / 3) : d * (m / 2);
        const int sign = sparse || w == 3 ? 1 : -1;
        for (int i = 0; i < (opposite ? w / 2 : w); ++i) {
            const int a = i * n, b = (i + d) % w * n;
            if (affine) {
                // Каждый номер x повторён q раз, поэтому индекс q*y+j
                // в противоположном списке возвращает ровно y.
                for (int x = 0; x < n; ++x)
                    for (int j = 0; j < q; ++j) {
                        const int y = (multiplier * x + 5 * j + d * d) % n;
                        if (!g.insert(a + x, b + y))
                            return false;
                    }
            } else {
                // Позиция u в направлении с индексом left принадлежит
                // вершине ⌊(left + u(W−1))/L⌋. Справа читаем по столбцам.
                int u = 0;
                for (int col = 0; col < width; ++col)
                    for (int j = col; j < m; j += width) {
                        const int v = (offset + sign * j + m) % m;
                        const int x = (left + u++ * period) / l;
                        const int y = (right + v * period) / l;
                        if (!g.insert(a + x, b + y))
                            return false;
                    }
            }
        }
    }
    return true;
}

} // namespace gre::witness
