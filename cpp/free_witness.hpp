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

    // У разреженного графа быстрее расширять замкнутые шары из всех
    // вершин сразу. На очередном шаге читаем только предыдущие шары.
    int balls() const {
        std::vector<Word> current(matrix), following;
        std::vector<int> neighbors, offset;
        for (int i = 0; i < order; ++i) {
            current[i * width + i / 64] |= Word{1} << (i % 64);
            offset.push_back(static_cast<int>(neighbors.size()));
            for (int j = 0; j < width; ++j)
                for (Word v = matrix[i * width + j]; v; v &= v - 1)
                    neighbors.push_back(width * (64 * j + std::countr_zero(v)));
        }
        offset.push_back(static_cast<int>(neighbors.size()));
        for (int radius = 2;; ++radius) {
            following = current;
            bool full = true;
            for (int i = 0; i < order; ++i) {
                auto* out = &following[i * width];
                for (int j = offset[i]; j < offset[i + 1]; ++j) {
                    const auto* row = &current[neighbors[j]];
                    for (int t = 0; t < width; ++t)
                        out[t] |= row[t];
                }
                if (full) {
                    int count = 0;
                    for (int t = 0; t < width; ++t)
                        count += std::popcount(out[t]);
                    full = count == order;
                }
            }
            if (full)
                return radius;
            if (following == current)
                return 0;
            following.swap(current);
        }
    }

    // Симметрия расстояния позволяет проверять только пары i < j.
    // Уже посещённые вершины с меньшими номерами тоже служат посредниками.
    // Для двух слов держим фронт и маску ещё не открытых вершин в регистрах.
    int small_diameter() const {
        const Word all = ~Word{0};
        const Word tail = all >> (128 - order);
        int result = 0;
        for (int i = 0; i < order - 1; ++i) {
            const Word targets_lo = i < 64 ? all << i : 0;
            const Word targets_hi = i < 64 ? all : all << (i - 64);
            Word front_lo = matrix[2 * i], front_hi = matrix[2 * i + 1];
            Word missing_lo = ~(front_lo | (i < 64 ? Word{1} << i : 0));
            Word missing_hi = tail & ~(front_hi | (i < 64 ? 0 : Word{1} << (i - 64)));
            int radius = 1;
            while ((missing_lo & targets_lo) || (missing_hi & targets_hi)) {
                if (!(front_lo | front_hi))
                    return 0;
                Word next_lo = 0, next_hi = 0;
                for (; front_lo; front_lo &= front_lo - 1) {
                    const int j = 2 * std::countr_zero(front_lo);
                    next_lo |= matrix[j];
                    next_hi |= matrix[j + 1];
                }
                for (; front_hi; front_hi &= front_hi - 1) {
                    const int j = 2 * (64 + std::countr_zero(front_hi));
                    next_lo |= matrix[j];
                    next_hi |= matrix[j + 1];
                }
                front_lo = missing_lo & next_lo;
                front_hi = missing_hi & next_hi;
                missing_lo ^= front_lo;
                missing_hi ^= front_hi;
                ++radius;
            }
            result = std::max(result, radius);
        }
        return result;
    }

    // BFS в индуцированном графе на первых order вершинах. На каждом
    // шаге расширяем только текущую сферу и исключаем уже известные вершины.
    int eccentricity(int start, int order) {
        if (order <= 64) {
            const Word target = ~Word{0} >> (64 - order);
            Word sphere = Word{1} << start;
            Word missing = target ^ sphere;
            for (int d = 1;; ++d) {
                Word reached = 0;
                for (Word x = sphere; x; x &= x - 1)
                    reached |= matrix[std::countr_zero(x) * width];
                sphere = missing & reached;
                if (!sphere)
                    return 0;
                missing ^= sphere;
                if (!missing)
                    return d;
            }
        }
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
    if (size > 64 && size <= 128)
        return g.small_diameter();
    if (size > 64 && size <= 512 && degree <= 12)
        return g.balls();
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
    if (n < 4 || n > limit || w < 1 || (c > 1 && w < 2) || w > limit / n || c < 1 ||
        c > limit / (n * w))
        return 0;
    const int span = n * w, size = span * c;
    if (k < 3 || k >= n || l < (w > 1) || l > span - n || m < (c > 1) || m > size - span)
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
// Нечётное колесо из engine/free_wheel_long.py. Удаляем позицию 0 из
// двух рядов, попарно соединяем соседей и проверяем фактическую степень.
inline int odd_wheel(int n, int k, pybind11::tuple shifts) {
    if (n < 5 || n > 511 || n % 2 == 0 || k < 4 || k > 10 || k >= n || k % 2 || shifts.size() != 3)
        return 0;
    const int size = n + 1;
    Graph g(n);
    auto add = [&](int u, int v) {
        if (u && v)
            g.insert(u - 1, v - 1);
    };
    for (int i = 1; i < n; ++i)
        add(i, i + 1);
    add(n, 1);
    for (int group = 0; group < 3; ++group) {
        int pending = 0;
        auto values = shifts[group].cast<pybind11::tuple>();
        if (values.size() > 10)
            return 0;
        for (auto item : values) {
            int step = item.cast<int>() % (size / 2);
            if (step < 0)
                step += size / 2;
            const int d = 2 * step;
            for (int i = 0; i < size; i += 2) {
                if (group == 0)
                    add(i, (i + d) % size);
                else if (group == 1)
                    add(i + 1, (i + 1 + d) % size);
                else
                    add(i, (i + d + size - 1) % size);
            }
            if (group == 0)
                add(d, (size - d) % size);
            if (group == 2) {
                const int v = (d + size - 1) % size;
                if (pending) {
                    add(pending, v);
                    pending = 0;
                } else
                    pending = v;
            }
        }
    }
    return checked(g, n, k, 1, 0, 1, 0);
}
} // namespace gre::witness
