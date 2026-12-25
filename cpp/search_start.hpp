#pragma once
#include "search_graph.hpp"

namespace gre::search {
struct Random {
    Word state;
    // SplitMix64. Порядок выборок не зависит от реализации std::shuffle.
    Word next() {
        Word x = (state += 0x9e3779b97f4a7c15ULL);
        x = (x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x = (x^(x>>27))*0x94d049bb133111ebULL;
        return x^(x>>31);
    }
    int pick(int bound) { return int(next() % Word(bound)); }
    double uniform() { return double(next() >> 11) * 0x1.0p-53; }
    void shuffle(std::vector<int>& v) {
        for (int i = int(v.size()); i > 1; --i) std::swap(v[i-1], v[pick(i)]);
    }
};

struct Problem {
    int n, k, w, l, cap, target;
    bool joint = false, incremental = true;
    std::string start = "auto", method = "anneal";

    int size() const { return n*w; }
    void validate() const {
        check(n >= 4 && n <= max_order && 3 <= k && k < n && (n*k)%2 == 0,
              "Недопустимые параметры колеса");
        check(w >= 1 && w <= max_order/n, "Требуется 1 ≤ NW ≤ 4096");
        check(w == 1 ? l == 0 : (1 <= l && l <= n*(w-1) && (size()*l)%2 == 0),
              "Недопустимая внешняя квота");
        check(cap >= 0 && target >= 0, "Отрицательный порог");
        check(!joint || w > 1, "Совместный поиск задан без цилиндра");
        check(method == "anneal" || method == "local" || method == "tabu" || method == "random",
              "Неизвестный метод поиска");
        check(start == "auto" || start == "random" || start == "cyclic" ||
              start == "affine" || start == "shift" || start == "two_rows" || start == "permutation",
              "Неизвестный способ построения графа");
    }
};

inline bool cycle(int n, int u, int v) {
    return (u+1)%n == v || (v+1)%n == u;
}

inline Edges wheel_edges(const Graph& h) {
    Edges out;
    for (int u = 0; u < h.n; ++u) for (int v : h.rows[u])
        if (u < v && !cycle(h.n,u,v)) out.emplace_back(u,v);
    return out;
}
inline Edges external_edges(const Graph& g, int n) {
    Edges out;
    for (int u = 0; u < g.n; ++u) for (int v : g.rows[u])
        if (u/n < v/n) out.emplace_back(u,v);
    return out;
}

// §4.4 записки 02. position переводит метки двух рядов в порядок
// по выделенному гамильтонову циклу. Оба разорванных ребра остаются.
inline Edges two_rows(int n, int k) {
    check(n == 4*k+6 && k >= 8, "Два ряда требуют N=4K+6 и K≥8");
    int q = n/2, h = k+1;
    const bool small = k <= 9;
    int a = small ? 5 : h, b = small ? 4 : h;
    std::vector<int> position(n), shifts;
    for (int i = 0; i < q; ++i) {
        position[(q-i)*a%q] = i;
        position[q+((small ? 1 : 0)+(i+1)*b)%q] = q+i;
    }
    if (small) {
        shifts = {0,1,3,7};
        if (k == 9) shifts.push_back(10);
    } else {
        for (int s = 0; s <= k-6; ++s) shifts.push_back(s);
        shifts.push_back(h);
    }
    Graph wheel(n,k);
    auto add = [&](int u,int v) { wheel.add(position[u],position[v]); };
    for (int i = 0; i < q; ++i) {
        for (int step : {a, small ? 8 : 6}) add(i,(i+step)%q);
        for (int step : {b, small ? 9 : 6}) add(q+i,q+(i+step)%q);
        for (int s : shifts) add(i,q+(i+s)%q);
    }
    return wheel_edges(wheel);
}

inline Edges construct_chords(const Problem& p, Random& rng, bool mix) {
    const int n = p.n, k = p.k;
    if (!mix && (p.start == "two_rows" || (p.start == "auto" && n == 4*k+6 && k >= 8)))
        return two_rows(n,k);
    std::vector<int> steps;
    for (int i = 2; 2*i < n; ++i) steps.push_back(i);
    if (mix) rng.shuffle(steps);
    if (!mix && p.start == "auto" && k >= 4 && k < n-1) {
        // Для циркулянта достаточно одного источника. Переберём все
        // одношаговые варианты и ограниченное число остальных.
        const int use = (k-2)/2;
        const int tries = use == 1 ? int(steps.size()) : std::min(32, 4000000/(n*k)+1);
        std::vector<int> candidate = steps, dist(n), queue(n);
        std::pair<int,int> best{n,n};
        for (int j = 0; j < tries; ++j) {
            if (use == 1) std::swap(candidate[0], candidate[j]);
            else if (j) rng.shuffle(candidate);
            std::fill(dist.begin(),dist.end(),-1);
            dist[0] = 0;
            queue[0] = 0;
            int end = 1;
            for (int i = 0; i < end && end < n; ++i) {
                int u = queue[i];
                auto push = [&](int x) {
                    if (dist[x] == -1) { dist[x] = dist[u]+1; queue[end++] = x; }
                };
                push((u+1)%n);
                push((u+n-1)%n);
                if (k%2) push((u+n/2)%n);
                for (int m = 0; m < use; ++m) {
                    push((u+candidate[m])%n);
                    push((u+n-candidate[m])%n);
                }
            }
            int d = dist[queue[n-1]];
            std::pair<int,int> score{d, int(std::count(dist.begin(),dist.end(),d))};
            if (score < best) { best = score; steps = candidate; }
            if (d == 2) break;
        }
    }

    Edges result;
    for (int j = 0; j < (k-2)/2; ++j)
        for (int i = 0; i < n; ++i) result.push_back(edge(i,(i+steps[j])%n));
    if (k%2) {
        if (!mix && n >= 6 && k == 3 && p.start == "auto") {
            int best_step = n/2, best_d = n/4+1;
            std::vector<int> d(n), queue(n);
            for (int step = 3; step < n-1; step += 2) {
                // Отражение i -> 1-i меняет чётность, поворот на два
                // транзитивен внутри каждого класса чётности.
                std::fill(d.begin(),d.end(),-1);
                d[0] = 0;
                queue[0] = 0;
                int end = 1;
                for (int t = 0; t < end && end < n; ++t) {
                    int u = queue[t], add = u%2 ? n-step : step;
                    for (int v : {(u+1)%n,(u+n-1)%n,(u+add)%n}) if (d[v] == -1) {
                        d[v] = d[u]+1;
                        queue[end++] = v;
                    }
                }
                if (d[queue[n-1]] < best_d) { best_d = d[queue[n-1]]; best_step = step; }
            }
            if (best_step == n/2)
                for (int i = 0; i < n/2; ++i) result.emplace_back(i,i+n/2);
            else for (int i = 0; i < n; i += 2) result.push_back(edge(i,(i+best_step)%n));
        } else {
            for (int i = 0; i < n/2; ++i) result.emplace_back(i,i+n/2);
        }
    }
    if (mix && k < n-1) {
        Graph used(n,result);
        const int count = int(result.size());
        for (int t = 0; t < 4*count; ++t) {
            int i = rng.pick(count), j = rng.pick(count);
            auto [u,v] = result[i];
            auto [x,y] = result[j];
            if (rng.pick(2)) std::swap(x,y);
            if (u == x || v == y || cycle(n,u,x) || cycle(n,v,y) || used.has(u,x) || used.has(v,y)) continue;
            used.erase(u,v);
            used.erase(x,y);
            used.add(u,x);
            used.add(v,y);
            result[i] = edge(u,x);
            result[j] = edge(v,y);
        }
    }
    return result;
}

inline Graph make_wheel(const Problem& p, const Edges& chords) {
    Graph h(p.n,p.k);
    check(int(chords.size()) == p.n*(p.k-2)/2, "Неверное количество хорд");
    for (int i = 0; i < p.n; ++i) h.add(i,(i+1)%p.n);
    for (auto [x,y] : chords) h.add(x,y);
    h.quota(p.k);
    return h;
}

inline Edges construct_external(const Problem& p, Random& rng, bool mix) {
    const int n = p.n, w = p.w, l = p.l, size = p.size();
    Edges out;
    if (w == 1) return out;
    out.reserve(size*l/2);
    if (w == 2) {
        int mul = (p.start == "affine" && n%2) ? 2 : 1;
        for (int i = 0; i < n; ++i) for (int s = 0; s < l; ++s)
            out.emplace_back(i,n+(mul*i+s)%n);
    } else if (w == 3 && (l == 2 || l == 3 || l == 4)) {
        for (int a = 0; a < 3; ++a) for (int i = 0; i < n; ++i) {
            int b = (a+1)%3;
            out.emplace_back(a*n+i,b*n+i);
            if (l == 4 || (l == 3 && i%2 == 0))
                out.emplace_back(a*n+i,b*n+(i+1)%n);
        }
    } else if (l == 1) {
        // При чётном W чередуем два паросочетания колёс, при
        // нечётном W свой чётный номер соединяем с нечётным в следующем.
        if (w%2 == 0) {
            for (int i = 0; i < n; ++i) for (int a = i%2; a < w; a += 2)
                out.emplace_back(a*n+i,((a+1)%w)*n+i);
        } else {
            for (int i = 0; i < n; i += 2) for (int a = 0; a < w; ++a)
                out.emplace_back(a*n+i,((a+1)%w)*n+i+1);
        }
    } else {
        // Циклические шаги по x=a+Wi. При нечётном L и чётном N
        // используем половину шага 1. Связность дают шаги 1 либо
        // 2 вместе с паросочетанием между соседними колёсами.
        auto index = [&](int x) { return x%w*n + (x%size)/w; };
        int first = 1;
        if (l%2) {
            if (n%2) {
                for (int x = 0; x < size/2; ++x) out.emplace_back(index(x),index(x+size/2));
            } else {
                for (int x = 0; x < size; x += 2) out.emplace_back(index(x),index(x+1));
                first = 2;
            }
        }
        for (int s = first, left = l/2; left; ++s) if (s%w != 0) {
            for (int x = 0; x < size; ++x) out.emplace_back(index(x),index(x+s));
            --left;
        }
    }
    if (mix || p.start == "permutation") {
        std::vector<int> label(size);
        std::iota(label.begin(),label.end(),0);
        for (int a = 0; a < w; ++a) for (int i = n; i > 1; --i)
            std::swap(label[a*n+i-1],label[a*n+rng.pick(i)]);
        for (auto& [u,v] : out) { u = label[u]; v = label[v]; }
    }
    return out;
}
}
