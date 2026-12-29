#pragma once

#include "free_witness.hpp"

#include <algorithm>
#include <array>
#include <numeric>

namespace gre::witness {
namespace affine_detail {

constexpr int capacity = 128;

// _thin_links и _affine_links работают в локальной нумерации копий.
// Перевод в окончательные номера выполняется только при вставке ребра.
template <class Insert>
inline bool connect(int size, int copies, int quota, int stride, Insert insert) {
    if (copies == 1)
        return true;
    while (std::gcd(size, stride) != 1)
        ++stride;
    const int q = quota / (copies - 1);
    if (q == 0) {
        const int t = size * quota / (copies - 1);
        const int r = size * quota % (copies - 1);
        std::array<int, capacity> start{};
        for (int i = 0; i < copies; ++i) {
            for (int j = 0; j < i; ++j) {
                const int d = std::min(i - j, copies - i + j);
                const int count = t + (d <= r / 2 || (r % 2 && 2 * d == copies));
                for (int h = 0; h < count; ++h) {
                    const int u = i * size + (start[i] + h) * stride % size;
                    const int v = j * size + (start[j] + h) * stride % size;
                    if (!insert(u, v))
                        return false;
                }
                start[i] += count;
                start[j] += count;
            }
        }
        return true;
    }

    // Сохраняем порядок первого появления, как в dict.fromkeys.
    // При ненулевом остатке последняя метка зарезервирована.
    const int r = quota % (copies - 1);
    std::array<bool, capacity> used{};
    std::array<int, capacity> shifts;
    int count = 0;
    for (int j = 0; j < q; ++j) {
        const int t = (size * j / q + j * (j + 1) / 2) % size;
        if (!used[t] && (!r || t != size - 1)) {
            used[t] = true;
            shifts[count++] = t;
        }
    }
    for (int t = 0; count < q; ++t)
        if (!used[t])
            shifts[count++] = t;
    shifts[q] = size - 1; // q ≤ size ≤ capacity/2
    for (int i = 0; i < copies; ++i) {
        for (int d = 1; d <= copies / 2; ++d) {
            const int j = (i + d) % copies;
            if (2 * d == copies && j < i)
                continue;
            const bool extra = d <= r / 2 || (r % 2 && 2 * d == copies);
            const bool half = copies % 2 && r % 2 && d == r / 2 + 1;
            for (int x = 0; x < size; ++x) {
                const int width = q + (extra || (half && x % 2 == 0));
                for (int t = 0; t < width; ++t) {
                    const int y = (stride * x + shifts[t]) % size;
                    if (!insert(i * size + x, j * size + y))
                        return false;
                }
            }
        }
    }
    return true;
}

} // namespace affine_detail

// Обе схемы из free_block.py. Проверка диаметра выполняется вызывающим кодом.
// В исходном графе нет рёбер, параметры проверены, NWC ≤ 128.
inline bool affine(Graph& g, int n, int k, int w, int l, int c, int m, bool recursive) {
    const int size = n * w;
    const int total = size * c;
    if (total > affine_detail::capacity)
        return false;

    // В нумерации по циклам шаг W в _template и шаг 1 в recursive_edges
    // дают одно и то же колесо. Антипод проводим только из первой половины.
    for (int offset = 0; offset < total; offset += n) {
        for (int x = 0; x < n; ++x)
            for (int j = 1; j <= k / 2; ++j)
                if (!g.insert(offset + x, offset + (x + j) % n))
                    return false;
        if (k % 2)
            for (int x = 0; x < n / 2; ++x)
                if (!g.insert(offset + x, offset + x + n / 2))
                    return false;
    }

    // Одинаковую схему межслойных рёбер сразу повторяем во всех цилиндрах.
    std::array<int, affine_detail::capacity> label;
    for (int x = 0; x < total; ++x)
        label[x] = recursive ? x : x / size * size + x % w * n + x % size / w;
    const auto inside = [&](int x, int y) {
        for (int offset = 0; offset < total; offset += size)
            if (!g.insert(offset + label[x], offset + label[y]))
                return false;
        return true;
    };

    if (recursive) {
        if (!affine_detail::connect(n, w, l, k, inside))
            return false;
    } else if (l == 1 && w % 2 == 0) {
        for (int i = 0; i < n; ++i)
            for (int j = i % 2; j < w; j += 2)
                if (!inside(i * w + j, i * w + (j + 1) % w))
                    return false;
    } else {
        std::array<int, affine_detail::capacity> steps;
        int first = 0, last = 0;
        for (int j = 1; j < (size + 1) / 2; ++j)
            if (j % w)
                steps[last++] = j;
        if (l % 2) {
            if (n % 2) {
                for (int x = 0; x < size / 2; ++x)
                    if (!inside(x, x + size / 2))
                        return false;
            } else {
                ++first;
                for (int x = 0; x < size; x += 2)
                    if (!inside(x, x + 1))
                        return false;
            }
        }
        for (int i = 0; i < l / 2; ++i) {
            const int step = i % 2 ? steps[--last] : steps[first++];
            for (int x = 0; x < size; ++x)
                if (!inside(x, (x + step) % size))
                    return false;
        }
    }

    int stride = k + l;
    if (!recursive) {
        stride = 1;
        while ((stride + 1) * (stride + 1) <= size)
            ++stride;
    }
    return affine_detail::connect(size, c, m, stride,
                                  [&](int x, int y) { return g.insert(label[x], label[y]); });
}

} // namespace gre::witness
