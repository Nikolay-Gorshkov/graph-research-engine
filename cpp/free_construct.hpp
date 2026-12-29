/** Точные верхние оценки по фиксированным конструкциям для небольших графов. */
#pragma once

#include "free_affine.hpp"
#include "free_layers.hpp"

namespace gre::witness {
// Ограничения совпадают с областью Python, включая чётность при доборе.
// Отклонённый граф не может дать верхнюю оценку.
inline int construction(int n, int k, int w, int l, int c, int m, int kind) {
    if (n < 4 || n > 128 || w < 2 || w > 128 / n || c < 1 || c > 128 / (n * w))
        return 0;
    const int span = n * w, size = span * c;
    if (k < 3 || k >= n || l < 1 || l > span - n || m < (c > 1) || m > size - span || (n * k) % 2 ||
        (span * l) % 2 || (size * m) % 2)
        return 0;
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
    default:
        return 0;
    }
    return checked(g, n, k, w, l, c, m);
}
} // namespace gre::witness
