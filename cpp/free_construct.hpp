/** Точные верхние оценки по фиксированным конструкциям для небольших графов. */
#pragma once

#include "free_affine.hpp"
#include "free_layers.hpp"
#include "free_dense.hpp"
#include "free_sparse.hpp"
#include "free_double.hpp"
#include "free_orbits.hpp"

namespace gre::witness {
inline constexpr int construction_kinds = 11;

// Те же три цилиндра и распределение концов, что в free_direct._ports.
inline bool ports(Graph& g, int n, int k, int w, int l, int c, int m, int kind) {
    if (m < 1 || m >= c - 1)
        return false;
    const int size = n * w, period = c - 1;
    Graph base(size);
    if (kind == 8 ? !affine(base, n, k, w, l, 1, 0, true)
                  : kind == 9 ? !sparse(base, n, k, w, l) : !layers(base, n, k, w, l))
        return false;
    for (int x = 0; x < size; ++x)
        for (int y = x + 1; y < size; ++y)
            if (base.edge(x, y))
                for (int offset = 0; offset < g.order; offset += size)
                    if (!g.insert(offset + x, offset + y))
                        return false;

    int stride = kind == 8 ? 2 : 1;
    while (std::gcd(size, stride) != 1)
        ++stride;
    // В периоде направлений d и −d соседствуют. При нечётном остатке
    // направление C/2 ставим первым, иначе последним.
    const int first = size * m % period % 2;
    for (int d = 1; d <= c / 2; ++d) {
        const bool opposite = 2 * d == c;
        const int left = opposite ? (first ? 0 : period - 1) : first + 2 * (d - 1);
        const int right = opposite ? left : left + 1;
        for (int t = 0; left + t < size * m; t += period) {
            const int x = (left + t) / m * stride % size;
            const int y = (right + t) / m * stride % size;
            for (int i = 0; i < (opposite ? c / 2 : c); ++i)
                if (!g.insert(i * size + x, (i + d) % c * size + y))
                    return false;
        }
    }
    return true;
}

// Ограничения совпадают с областью Python, включая чётность при доборе.
// Отклонённый граф не может дать верхнюю оценку.
inline int construction(int n, int k, int w, int l, int c, int m, int kind) {
    if (n < 4 || n > 128 || w < 2 || w > 128 / n || c < 1 || c > 128 / (n * w))
        return 0;
    const int span = n * w, size = span * c;
    if (k < 3 || k >= n || l < 1 || l > span - n || m < (c > 1) || m > size - span || (n * k) % 2 ||
        (span * l) % 2 || (size * m) % 2)
        return 0;
    if (kind == 6)
        return orbit_diameter(n, k, w, l, c, m);
    Graph g(size);
    switch (kind) {
    case 0:
        if (c != 1 || !layers(g, n, k, w, l))
            return 0;
        break;
    case 1:
    case 2:
        if (kind == 1 && c == 1)
            return 0;
        if (!affine(g, n, k, w, l, c, m, kind == 2))
            return 0;
        break;
    case 3: {
        int certified = 0;
        if (c != 1 || !dense(g, n, k, w, l, &certified))
            return 0;
        if (certified)
            return certified;
        break;
    }
    case 4:
        if (c != 1 || !sparse(g, n, k, w, l))
            return 0;
        return sparse_diameter(g, n, k, w, l);
    case 5:
        if (c != 2 || !cyclic(g, n, k, w, l, m))
            return 0;
        break;
    case 7: {
        if (c != 1 || w % 2 || size < 16)
            return 0;
        const int half = w / 2;
        int degree = std::max(int(half > 1), l * (half - 1) / (w - 1));
        degree += n * half * degree % 2;
        if (!cyclic(g, n, k, half, degree, l - degree))
            return 0;
        break;
    }
    case 8:
    case 9:
    case 10:
        if (!ports(g, n, k, w, l, c, m, kind))
            return 0;
        break;
    default:
        return 0;
    }
    return checked(g, n, k, w, l, c, m);
}
} // namespace gre::witness
