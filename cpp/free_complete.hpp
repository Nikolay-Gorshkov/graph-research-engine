/** Прямой вывод графа для полных слоёв (§4.2 и engine/free_full.py). */
#pragma once

#include "free_witness.hpp"

namespace gre::witness {

// Номера слоёв 0,1 и 2,3. В каждом цилиндре один и тот же разрез
// на части [0,cut) и [cut,n), второй интервал может быть пуст.
// Проверка идёт по построенной матрице до переноса рёбер в Python.
inline pybind11::object complete_layers(int n, int l, int c, int m) {
    namespace py = pybind11;
    if (n < 4 || n > 512 || l < 1 || l > n || (c != 1 && c != 2) ||
        (c == 1 ? m != 0 : (m < 1 || m > 2 * n)))
        return py::none();
    const int size = 2 * n * c;
    const int cut = (m == 1 && 2 * l < n && n <= 4 * l) ? n / 2 : n;
    Graph g(size);
    for (int u = 0; u < size; ++u) {
        const int layer = u / n, x = u % n;
        for (int v = u + 1; v < (layer + 1) * n; ++v)
            if (!g.insert(u, v))
                return py::none();
        const int offset = x < cut ? 0 : cut;
        const int local = x - offset, length = x < cut ? cut : n - cut;
        if (layer % 2 == 0) {
            const int start = (layer + 1) * n + offset;
            for (int j = 0; j < l; ++j)
                if (!g.insert(u, start + (local + j) % length))
                    return py::none();
        }
        if (layer >= 2 || c == 1)
            continue;
        if (m == 1) {
            const int partner = offset == 0 ? (2 + layer) * n + (length - local - layer) % length
                                            : (3 - layer) * n + offset + (local + layer) % length;
            if (!g.insert(u, partner))
                return py::none();
        } else {
            for (int other = 0; other < 2; ++other)
                for (int j = 0; j < (m + (other == layer)) / 2; ++j)
                    if (!g.insert(u, (2 + other) * n + (x + j) % n))
                        return py::none();
        }
    }

    const int d = checked(g, n, n - 1, 2, l, c, m);
    if (!d)
        return py::none();
    const int count = size * (n - 1 + l + m) / 2;
    py::list pairs(count);
    std::vector<py::int_> labels;
    labels.reserve(size);
    for (int i = 0; i < size; ++i)
        labels.emplace_back(i);
    int index = 0;
    for (int u = 0; u < size; ++u) {
        for (int j = u / 64; j < g.width; ++j) {
            Word row = g.matrix[u * g.width + j];
            if (j == u / 64)
                row &= (~Word{1}) << (u % 64);
            for (; row; row &= row - 1) {
                const int v = 64 * j + std::countr_zero(row);
                if (index >= count)
                    return py::none();
                PyObject* pair = PyTuple_Pack(2, labels[u].ptr(), labels[v].ptr());
                if (!pair)
                    throw py::error_already_set();
                PyList_SET_ITEM(pairs.ptr(), index++, pair);
            }
        }
    }
    if (index != count)
        return py::none();
    return py::make_tuple(d, pairs);
}
} // namespace gre::witness
