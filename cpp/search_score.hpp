#pragma once
#include "search_start.hpp"

namespace gre::search {
// Дальние пары в обеих ориентациях для наведения и q в одной
// ориентации для сравнения решений.
struct Violations {
    int n = 0, stride = 0, q = 0;
    Mask far;
    void reset(const Graph& g) {
        n = g.n;
        stride = g.stride;
        far.resize(n*stride);
        q = 0;
    }
    void toggle(int u, int v, int delta) {
        far[u*stride+v/64] ^= bit(v);
        far[v*stride+u/64] ^= bit(u);
        q += delta;
    }
    Edge witness(Random& rng) const {
        if (!q) return {-1,-1};
        int u = rng.pick(n);
        int start = rng.pick(stride);
        for (int i = 0; i < n; ++i, u = (u+1)%n) {
            for (int j = 0; j < stride; ++j) {
                int col = (start+j)%stride;
                Word bits = far[u*stride+col];
                if (bits) {
                    int rank = rng.pick(std::popcount(bits));
                    while (rank--) bits &= bits-1;
                    return {u,64*col+std::countr_zero(bits)};
                }
            }
        }
        throw std::logic_error("Повреждён счётчик дальних пар");
    }
};

struct Score {
    int t = 0;
    bool local = false, dense = false;
    Violations current, trial;
    std::vector<std::uint16_t> cover;
    Mask seen, next;

    void compute(const Graph& g, Violations& result) {
        result.reset(g);
        if (dense) return;
        const int n = g.n, width = g.stride;
        if (t == 2 && width == 1) {
            Word full = n == 64 ? ~Word{} : bit(n)-1;
            for (int u = 0; u < n; ++u) {
                Word reachable = g.adj[u] | bit(u);
                for (int v : g.rows[u]) reachable |= g.adj[v];
                result.far[u] = full & ~reachable;
                result.q += std::popcount(result.far[u]);
            }
        } else if (t == 2) {
            g.balls2(result.far);
            for (int u = 0; u < n; ++u) {
                for (int j = 0; j < width; ++j) {
                    Word& bits = result.far[u*width+j];
                    bits = ~bits;
                    if (j == width-1 && n%64) bits &= bit(n)-1;
                    result.q += std::popcount(bits);
                }
            }
        } else {
            seen.resize(n);
            next.resize(n);
            for (int col = 0; col < width; ++col) {
                int length = std::min(n-64*col,64);
                Word full = length == 64 ? ~Word{} : bit(length)-1;
                for (int u = 0; u < n; ++u)
                    seen[u] = g.adj[u*width+col] | (u/64 == col ? bit(u) : 0);
                for (int r = 1; r < t; ++r) {
                    Word common = full;
                    for (int u = 0; u < n; ++u) {
                        Word bits = seen[u];
                        if (bits != full)
                            for (int v : g.rows[u]) bits |= seen[v];
                        common &= bits;
                        next[u] = bits;
                    }
                    seen.swap(next);
                    if (common == full) break;
                }
                for (int u = 0; u < n; ++u) {
                    Word bits = full & ~seen[u];
                    result.far[u*width+col] = bits;
                    result.q += std::popcount(bits);
                }
            }
        }
        result.q /= 2;
    }

    // В треугольной таблице достаточно uint16 при n ≤ 4096.
    std::uint16_t& count(int u, int v) {
        if (u > v) std::swap(u,v);
        return cover[v*(v-1)/2+u];
    }
    void prepare(const Graph& g, int threshold, bool incremental) {
        t = threshold;
        dense = t >= 2 && 2*int(g.rows[0].size()) >= g.n-1;
        local = t == 2 && incremental && !dense;
        if (!local) {
            compute(g,current);
            return;
        }
        current.reset(g);
        std::fill(current.far.begin(),current.far.end(),0);
        cover.assign(g.n*(g.n-1)/2,0);
        for (int u = 0; u < g.n; ++u) {
            const auto& row = g.rows[u];
            for (int v : row) if (u < v) ++count(u,v);
            for (int a = 0; a < int(row.size()); ++a)
                for (int b = 0; b < a; ++b) ++count(row[a], row[b]);
        }
        for (int u = 0; u < g.n; ++u) for (int v = u+1; v < g.n; ++v)
            if (!count(u,v)) current.toggle(u,v,1);
    }
    void change(int u, int v, int sign) {
        auto& value = count(u,v);
        if (sign > 0) {
            if (value++ == 0) current.toggle(u,v,-1);
        } else {
            if (--value == 0) current.toggle(u,v,1);
        }
    }
    void edit(Graph& g, int u, int v, int sign) {
        // Удаляем ребро перед просмотром соседей, добавляем после него.
        if (sign < 0) g.erase(u,v);
        if (local) {
            change(u,v,sign);
            for (int x : g.rows[u]) change(x,v,sign);
            for (int x : g.rows[v]) change(x,u,sign);
        }
        if (sign > 0) g.add(u,v);
    }
    int evaluate(const Graph& g) {
        if (local || dense) return current.q;
        compute(g,trial);
        return trial.q;
    }
    void commit() {
        if (!local && !dense) std::swap(current,trial);
    }
};
}
