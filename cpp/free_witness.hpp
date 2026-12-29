/**
 * @file free_witness.hpp
 * @brief Точная проверка графа свободной задачи. Ноль передаёт управление
 * проверяющему коду Python, который также даёт подробную диагностику.
 */
#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <vector>

#include <pybind11/pybind11.h>

namespace gre::witness {
using Word = std::uint64_t;
constexpr int limit = 4096;

struct Graph {
    int order, width;
    std::vector<Word> matrix;
    std::vector<Word> seen, front, next;

    explicit Graph(int n)
        : order(n), width((n + 63) / 64), matrix(n * width), seen(width), front(width),
          next(width) {}

    bool edge(int i, int j) const {
        return (matrix[i * width + j / 64] >> (j % 64)) & 1;
    }

    bool insert(int i, int j) {
        if (i < 0 || j < 0 || i >= order || j >= order || i == j || edge(i, j))
            return false;
        matrix[i * width + j / 64] |= Word{1} << (j % 64);
        matrix[j * width + i / 64] |= Word{1} << (i % 64);
        return true;
    }

    // Копии могут начинаться внутри слова. Берём до 64 бит строки с позиции offset.
    Word chunk(int i, int offset, int length) const {
        const int shift = offset % 64;
        const auto* src = &matrix[i * width + offset / 64];
        Word bits = src[0] >> shift;
        if (shift + length > 64)
            bits |= src[1] << (64 - shift);
        if (length < 64)
            bits &= (Word{1} << length) - 1;
        return bits;
    }

    bool copy(int i, int period, int degree) const {
        const int local = i % period;
        int count = 0;
        for (int j = 0; j < period; j += 64) {
            const int len = std::min(period - j, 64);
            const Word bits = chunk(i, i - local + j, len);
            if (i != local && bits != chunk(local, j, len))
                return false;
            count += std::popcount(bits);
        }
        return count == degree;
    }

    // BFS в индуцированном графе на первых order вершинах. На каждом
    // шаге расширяем только текущую сферу и исключаем уже известные вершины.
    int eccentricity(int start, int order) {
        const int words = (order + 63) / 64;
        const Word last = ~Word{0} >> (words * 64 - order);
        std::fill_n(front.begin(), words, 0);
        front[start / 64] = Word{1} << (start % 64);
        std::copy_n(front.begin(), words, seen.begin());
        int left = order - 1;
        for (int depth = 1;; ++depth) {
            std::fill_n(next.begin(), words, 0);
            for (int j = 0; j < words; ++j) {
                for (Word x = front[j]; x; x &= x - 1) {
                    const int u = 64 * j + std::countr_zero(x);
                    const auto* src = &matrix[u * width];
                    for (int h = 0; h < words; ++h)
                        next[h] |= src[h];
                }
            }
            next[words - 1] &= last;
            int added = 0;
            for (int j = 0; j < words; ++j) {
                next[j] &= ~seen[j];
                added += std::popcount(next[j]);
                seen[j] |= next[j];
            }
            if (!added)
                return 0;
            left -= added;
            if (!left)
                return depth;
            front.swap(next);
        }
    }
};

// Используем только обычные списки и кортежи, без вызова пользовательских методов.
inline Py_ssize_t length(PyObject* obj) {
    if (PyList_CheckExact(obj))
        return PyList_GET_SIZE(obj);
    if (PyTuple_CheckExact(obj))
        return PyTuple_GET_SIZE(obj);
    return -1;
}

inline PyObject* item(PyObject* obj, Py_ssize_t i) {
    return PyList_CheckExact(obj) ? PyList_GET_ITEM(obj, i) : PyTuple_GET_ITEM(obj, i);
}

// Проверяем каждую квоту, в том числе у построенных напрямую графов.
inline int checked(Graph& g, int n, int k, int w, int l, int c, int m) {
    const int span = n * w, size = span * c, degree = k + l + m;
    for (int i = 0; i < size; ++i) {
        if (!g.edge(i, (i / n) * n + (i + 1) % n) || !g.copy(i, n, k))
            return 0;
        if (w > 1 && !g.copy(i, span, k + l))
            return 0;
        if (c > 1 && !g.copy(i, size, degree))
            return 0;
    }
    if (c > 1 && !g.eccentricity(0, span))
        return 0;
    if (degree == size - 1)
        return 1;
    if (2 * degree > size - 2)
        return 2;
    int result = 0;
    for (int i = 0; i < size; ++i) {
        const int radius = g.eccentricity(i, size);
        if (!radius)
            return 0;
        result = std::max(result, radius);
    }
    return result;
}

inline int diameter(int n, int k, int w, int l, int c, int m, pybind11::handle edges) {
    if (n < 4 || n > limit || w < 1 || w > limit / n || c < 1 || c > limit / (n * w))
        return 0;
    const int span = n * w, size = span * c;
    if (k < 3 || k >= n || l < 0 || l > span - n || m < 0 || m > size - span)
        return 0;
    const int degree = k + l + m;
    const auto count = length(edges.ptr());
    if (count < 0 || count != size * degree / 2 || (size * degree) % 2)
        return 0;
    Graph g(size);
    for (Py_ssize_t i = 0; i < count; ++i) {
        auto* pair = item(edges.ptr(), i);
        if (length(pair) != 2)
            return 0;
        auto *a = item(pair, 0), *b = item(pair, 1);
        if (!PyLong_CheckExact(a) || !PyLong_CheckExact(b))
            return 0;
        int overflow = 0;
        const long u = PyLong_AsLongAndOverflow(a, &overflow);
        if (overflow || u < 0 || u >= size)
            return 0;
        const long v = PyLong_AsLongAndOverflow(b, &overflow);
        if (overflow || v < 0 || v >= size || !g.insert(u, v))
            return 0;
    }
    return checked(g, n, k, w, l, c, m);
}
} // namespace gre::witness
