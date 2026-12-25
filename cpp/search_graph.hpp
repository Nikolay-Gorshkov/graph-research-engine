#pragma once

#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace gre::search {
using Edge = std::pair<int, int>;
using Edges = std::vector<Edge>;
using Word = std::uint64_t;
using Vertex = std::uint16_t;
using Mask = std::vector<Word>;
constexpr int max_order = 4096;

inline void check(bool valid, const char* message) {
    if (!valid) throw std::invalid_argument(message);
}
inline int order(int n) {
    check(n > 0 && n <= max_order, "Число вершин должно быть от 1 до 4096");
    return n;
}
inline Word bit(int i) { return Word{1} << (i & 63); }
inline Edge edge(int u, int v) { return {std::min(u,v), std::max(u,v)}; }

// Порядок соседей детерминирован и не меняется при откате.
struct Graph {
    int n, stride;
    std::vector<std::vector<Vertex>> rows;
    Mask adj;

    explicit Graph(int size, int degree = 0)
        : n(order(size)), stride((n + 63) / 64), rows(n), adj(n*stride) {
        if (degree) for (auto& row : rows) row.reserve(degree);
    }
    Graph(int size, const Edges& edges) : Graph(size) {
        for (auto [u,v] : edges) add(u,v);
    }

    bool has(int u, int v) const { return (adj[u*stride + v/64] & bit(v)) != 0; }
    void add_dir(int u, int v) {
        auto& row = rows[u];
        if (row.empty() || row.back() < v) row.push_back(v);
        else row.insert(std::lower_bound(row.begin(), row.end(), v), v);
        adj[u*stride + v/64] |= bit(v);
    }
    void add(int u,int v) {
        check(0 <= u && u < n && 0 <= v && v < n && u != v, "Петля или неверная вершина");
        check(!has(u,v), "Повтор ребра");
        add_dir(u,v);
        add_dir(v,u);
    }
    void erase_dir(int u, int v) {
        auto& row = rows[u];
        row.erase(std::lower_bound(row.begin(), row.end(), v));
        adj[u*stride + v/64] &= ~bit(v);
    }
    void erase(int u, int v) {
        erase_dir(u,v);
        erase_dir(v,u);
    }
    void quota(int degree) const {
        for (const auto& row : rows)
            check(int(row.size()) == degree, "Нарушена квота вершины");
    }

    // t < 0: полный диаметр. Иначе -1 означает также нарушение порога.
    int bfs(int t = -1) const {
        std::vector<int> queue(n), dist(n);
        int result = 0;
        for (int s = 0; s < n; ++s) {
            std::fill(dist.begin(), dist.end(), -1);
            dist[s] = 0;
            queue[0] = s;
            int end = 1;
            for (int head = 0; head < end && end < n; ++head) {
                int u = queue[head];
                if (dist[u] == t) return -1;
                for (int v : rows[u]) if (dist[v] < 0) {
                    dist[v] = dist[u] + 1;
                    queue[end++] = v;
                }
            }
            if (end != n) return -1;
            result = std::max(result, dist[queue[n-1]]);
        }
        return result;
    }

    // За один шаг распространяем до 64 независимых меток источников.
    int parallel_bfs(int t = -1) const {
        Mask seen(n), next(n);
        int result = 0;
        for (int first = 0; first < n; first += 64) {
            int length = std::min(n-first,64);
            Word full = length == 64 ? ~Word{} : bit(length) - 1;
            std::fill(seen.begin(), seen.end(), 0);
            for (int i = 0; i < length; ++i) seen[first+i] = bit(i);
            int depth = 0;
            if (n == 1) return 0;
            while (true) {
                if (depth == t) return -1;
                ++depth;
                Word common = full, change = 0;
                for (int u = 0; u < n; ++u) {
                    Word mask = seen[u];
                    if (mask != full)
                        for (int v : rows[u]) mask |= seen[v];
                    change |= seen[u] ^ mask;
                    common &= mask;
                    next[u] = mask;
                }
                if (common == full) break;
                if (!change) return -1;
                seen.swap(next);
            }
            result = std::max(result, depth);
        }
        return result;
    }

    void balls2(Mask& balls) const {
        balls = adj;
        for (int u = 0; u < n; ++u) {
            Word *reach = balls.data() + u*stride;
            reach[u/64] |= bit(u);
            for (int v : rows[u]) {
                const Word *nbr = adj.data() + v*stride;
                for (int j = 0; j < stride; ++j) reach[j] |= nbr[j];
            }
        }
    }

    bool within(int t) const {
        if (t <= 0) return t == 0 && n == 1;
        if (t == 1)
            return std::all_of(rows.begin(), rows.end(), [&](const auto& r) {
                return int(r.size()) == n-1;
            });
        if (t == 2 && stride == 1) {
            Word full = n == 64 ? ~Word{} : bit(n)-1;
            for (int u = 0; u < n; ++u) {
                Word reach = adj[u] | bit(u);
                for (int v : rows[u]) reach |= adj[v];
                if (reach != full) return false;
            }
            return true;
        }
        if (t > 4) return (t > 32 ? bfs(t) : parallel_bfs(t)) >= 0;
        Mask balls;
        if (t > 2) balls2(balls);
        // Проверка встречи шаров. Для несмежных вершин при t=2
        // достаточно открытых окрестностей, при t=3 нужен один шар B2.
        const Mask& left = t == 4 ? balls : adj;
        const Mask& right = t == 2 ? adj : balls;
        for (int u = 0; u < n; ++u) for (int v = u+1; v < n; ++v) {
            if (has(u,v)) continue;
            bool met = false;
            for (int j = 0; j < stride; ++j)
                if (left[u*stride+j] & right[v*stride+j]) { met = true; break; }
            if (!met) return false;
        }
        return true;
    }
    int diameter() const {
        if (n == 1) return 0;
        if (within(1)) return 1;
        // Минимальная степень даёт достаточный тест двух шагов даже
        // для нерегулярного графа.
        if (std::all_of(rows.begin(), rows.end(), [&](const auto& r) {
            return 2*int(r.size()) >= n-1;
        })) return 2;
        if (n <= 256) return parallel_bfs();
        int result = parallel_bfs(32);
        return result < 0 ? bfs() : result;
    }
};
}
