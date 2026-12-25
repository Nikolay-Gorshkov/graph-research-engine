#pragma once
#include "search_score.hpp"
#include <array>
#include <chrono>
#include <cmath>

namespace gre::search {
struct Snapshot {
    Edges chords, external;
    int diameter = -1;
};

// Колёса сжимаем в вершины, кратности храним отдельно. Проверять
// связность заново нужно только при исчезновении последней связи.
struct Layers {
    int w;
    std::vector<int> multiplicity, queue;
    std::vector<bool> reached;
    Graph adj;
    explicit Layers(int w)
        : w(w), multiplicity(w*w), queue(w), reached(w), adj(w) {}
    bool edit(int a, int b, int sign) {
        if (w <= 2) return false;
        int& count = multiplicity[std::min(a,b)*w+std::max(a,b)];
        count += sign;
        if (!count) { adj.erase(a,b); return true; }
        if (count == 1 && sign > 0) adj.add(a,b);
        return false;
    }
    bool connected() {
        if (w <= 2) return true;
        std::fill(reached.begin(),reached.end(),false);
        queue[0] = 0;
        reached[0] = true;
        int end = 1;
        for (int i = 0; i < end && end < w; ++i)
            for (int x : adj.rows[queue[i]]) if (!reached[x]) {
                reached[x] = true;
                queue[end++] = x;
            }
        return end == w;
    }
};

struct Move {
    bool internal = false;
    int count = 2;
    std::array<Edge,3> before{}, after{};
};

struct Board {
    const Problem& p;
    Graph h, g;
    Layers layers;
    Score score;

    Board(const Problem& problem, const Edges& chords, const Edges& external)
        : p(problem), h(make_wheel(p,chords)), g(p.size(),p.k+p.l), layers(p.w) {
        check(int(external.size()) == p.size()*p.l/2, "Неверное количество межколёсных рёбер");
        if (p.joint && p.cap) check(h.within(p.cap), "Колесо превышает порог совместного поиска");
        for (int a = 0; a < p.w; ++a) {
            for (int u = 0; u < p.n; ++u) for (int v : h.rows[u])
                if (u < v) g.add(a*p.n+u,a*p.n+v);
        }
        for (auto [x,y] : external) {
            check(x/p.n != y/p.n, "Внешнее ребро внутри колеса");
            g.add(x,y);
            layers.edit(x/p.n,y/p.n,1);
        }
        g.quota(p.k+p.l);
        check(layers.connected(), "Несвязный цилиндр");
    }
    Snapshot snapshot(int d) const { return {wheel_edges(h),external_edges(g,p.n),d}; }

    bool apply(const Move& m, bool undo) {
        bool may_split = false;
        for (int sign : {-1,1}) {
            const auto& edits = (sign < 0) != undo ? m.before : m.after;
            for (int i = 0; i < m.count; ++i) {
                auto [u,v] = edits[i];
                if (m.internal) {
                    if (sign < 0) h.erase(u,v);
                    else h.add(u,v);
                    for (int off = 0; off < p.size(); off += p.n)
                        score.edit(g,u+off,v+off,sign);
                } else {
                    may_split |= layers.edit(u/p.n,v/p.n,sign);
                    score.edit(g,u,v,sign);
                }
            }
        }
        if (undo) return true;
        if (may_split && !layers.connected()) return false;
        return !m.internal || !p.joint || !p.cap || h.within(p.cap);
    }

    int partner(int u, bool inside, Random& rng) const {
        if (inside) {
            const auto& row = h.rows[u];
            // Повторная выборка даёт равномерное распределение по хордам.
            int v;
            do { v = row[rng.pick(p.k)]; } while (cycle(p.n,u,v));
            return v;
        }
        const auto& row = g.rows[u];
        int i = rng.pick(p.l);
        int start = u/p.n*p.n;
        if (row[i] >= start) i += p.k;
        return row[i];
    }

    bool propose(Move& move, Random& rng, bool guided, bool longer) const {
        bool change_h = (p.w == 1 || p.joint) && p.k < p.n-1;
        bool change_ext = p.w > 1 && p.l < p.n*(p.w-1);
        if (!change_h && !change_ext) return false;
        for (int attempt = 0; attempt < 20; ++attempt) {
            bool internal = change_h && (!change_ext || rng.pick(4) == 0);
            move.internal = internal;
            const Graph& graph = internal ? h : g;
            int count = longer && attempt < 6 && graph.n >= 6 ? 3 : 2;
            move.count = count;
            int a = -1, b = -1;
            if (guided && attempt < 6 && score.current.q) {
                auto [u,v] = score.current.witness(rng);
                if (rng.pick(2)) v = g.rows[v][rng.pick(p.k+p.l)];
                a = internal ? u%p.n : u;
                b = internal ? v%p.n : v;
            }
            // (u_i,v_i) -> (u_i,v_{i+1}) по циклу из двух или трёх рёбер.
            if (a < 0) a = rng.pick(graph.n);
            if (b < 0) b = rng.pick(graph.n);
            move.before[0] = {a,partner(a,internal,rng)};
            move.before[1] = {partner(b,internal,rng),b};
            if (count == 3) {
                int x = rng.pick(graph.n);
                move.before[2] = {x,partner(x,internal,rng)};
            }
            bool legal = true;
            for (int i = 0; i < count && legal; ++i) {
                auto [u,v] = move.before[i];
                int x = move.before[(i+1)%count].second;
                if (u == x || graph.has(u,x) || (!internal && u/p.n == x/p.n)) legal = false;
                for (int j = 0; j < i; ++j) {
                    auto [s,z] = move.before[j];
                    if (s == u || s == v || z == u || z == v) legal = false;
                }
                move.after[i] = {u,x};
            }
            if (legal) return true;
        }
        return false;
    }
};

struct Counters {
    Word steps = 0, accepted = 0, restarts = 0, rejected = 0, tabu = 0;
    Word chord_moves = 0, long_moves = 0, improvements = 0, incremental = 0;
};
struct Walk {
    Random rng;
    Snapshot current, best;
    Word total = 0, stale = 0;
    std::array<int,24> forbidden{};
    Word cursor = 0;

    explicit Walk(Word seed) : rng{seed} {}
    int code(Edge e, bool internal) const {
        auto [u,v] = edge(e.first,e.second);
        int key = u*max_order+v+1;
        return internal ? -key : key;
    }
    bool tabu(const Move& m) const {
        for (int i = 0; i < m.count; ++i) {
            int k = code(m.after[i],m.internal);
            if (std::find(forbidden.begin(),forbidden.end(),k) != forbidden.end()) return true;
        }
        return false;
    }
    void remember(const Move& m) {
        for (int i = 0; i < m.count; ++i)
            forbidden[cursor++ % forbidden.size()] = code(m.before[i],m.internal);
    }
};
}
