#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace exact {
using U = std::uint64_t;
using Edge = std::pair<int,int>;
using Edges = std::vector<Edge>;

inline void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}
inline int arc(int n, int u, int v) {
    int diff = std::abs(u-v);
    return std::min(diff, n-diff);
}

inline void normalize(int n, int w, Edges &edges) {
    require(n >= 4 && n <= 4096 && w >= 1 && w <= 4096/n, "Нужны N ≥ 4, W ≥ 1 и NW ≤ 4096");
    for (auto &[u,v] : edges) {
        if (u > v) std::swap(u,v);
        require(0 <= u && u < v && v < n*w, "Петля или индекс вершины вне диапазона");
        require(w == 1 ? arc(n,u,v) > 1 : u/n != v/n, "Недопустимый тип добавленного ребра");
    }
    std::sort(edges.begin(), edges.end());
    require(std::adjacent_find(edges.begin(), edges.end()) == edges.end(), "Повтор ребра");
}

inline U factorial(int n) {
    U f = 1;
    for (int i=2;i<=n;++i) f *= i;
    return f;
}

struct Canon {
    Edges edges;
    U stabilizer = 0;
};

// Лексикографически сравниваем списки соседей. Если один является началом
// другого, первым идёт ДЛИННЫЙ список (включённое ребро кодируется нулём).
inline int compare_row(const std::vector<int> &a, const std::vector<int> &b) {
    const auto [i,j] = std::mismatch(a.begin(), a.end(), b.begin(), b.end());
    if (i == a.end()) return j == b.end() ? 0 : 1;
    if (j == b.end()) return -1;
    return *i < *j ? -1 : 1;
}

inline Canon dihedral(int n, const Edges &edges) {
    std::vector<std::vector<int>> adj(n), best(n);
    for (auto [u,v] : edges) {
        adj[u].push_back(v);
        adj[v].push_back(u);
    }
    // Для данного u сначала встречаются все пары с меньшим концом < u.
    // Поэтому после прохода по отсортированным рёбрам строки упорядочены.
    best = adj;
    U ties = 0;
    std::vector<int> row;
    for (int start=0; start<n; ++start) {
        for (int step : {1,-1}) {
            int order = 0;
            for (int i=0; i<n; ++i) {
                const auto &src = adj[(start + i*step+n)%n];
                row.clear();
                int cut = int((step>0 ? std::lower_bound(src.begin(),src.end(),start)
                                      : std::upper_bound(src.begin(),src.end(),start))-src.begin());
                if (step > 0) {
                    for (int j=cut; j<int(src.size()); ++j) row.push_back(src[j]-start);
                    for (int j=0; j<cut; ++j) row.push_back(src[j]+n-start);
                } else {
                    for (int j=cut; j>0; --j) row.push_back(start-src[j-1]);
                    for (int j=int(src.size()); j>cut; --j) row.push_back(start+n-src[j-1]);
                }
                if (!order) order = compare_row(row,best[i]);
                if (order > 0) break;
                if (order < 0) best[i] = row;
            }
            if (order < 0) ties = 1;
            if (order == 0) ++ties;
        }
    }
    Canon out{{},ties};
    out.edges.reserve(edges.size());
    for (int i=0;i<n;++i)
        for (int j : best[i]) if (j > i) out.edges.emplace_back(i,j);
    return out;
}

// Только связное паросочетание. Пустой результат означает, что требуется
// общий алгоритм (в том числе если сжатый граф имеет несколько компонент).
inline Canon matching_canon(int n, int w, const Edges &edges) {
    if (2*int(edges.size()) != n*w) return {};
    std::vector<int> mate(n*w,-1), order(w), rank(w);
    for (auto [u,v]:edges) {
        if (mate[u] != -1 || mate[v] != -1) return {};
        mate[u]=v;
        mate[v]=u;
    }
    Canon best;
    for (int root=0;root<w;++root) {
        std::fill(rank.begin(),rank.end(),-1);
        order[0] = root;
        rank[root] = 0;
        int seen=1;
        Edges image;
        image.reserve(edges.size());
        for (int u=0;u<n*w;++u) {
            if (u/n >= seen) return {};
            int v = mate[order[u/n]*n+u%n];
            if (rank[v/n]<0) {
                rank[v/n]=seen;
                order[seen++]=v/n;
            }
            int j = rank[v/n]*n+v%n;
            if (u<j) image.emplace_back(u,j);
        }
        if (!best.stabilizer || image<best.edges) best={std::move(image),1};
        else if (image==best.edges) ++best.stabilizer;
    }
    return best;
}

// У каждого уже назначенного колеса все блоки, ведущие в одну и ту же
// группу ещё не назначенных колёс, равны. Новая строка блоков уточняет
// группы. Внутри группы меньший блок обязан предшествовать большему.
class WheelCanon {
    int n,w;
    std::vector<std::vector<int>> blocks;
    std::vector<signed char> twins;
    std::vector<int> best;
    U multiplicity=0;
    const auto &block(int a, int b) const { return blocks[a*w+b]; }

    bool interchangeable(int a,int b) {
        auto &cached=twins[a*w+b];
        if (cached<0) {
            cached=block(a,b)==block(b,a);
            for (int c=0; cached && c<w; ++c)
                if (c!=a && c!=b && block(a,c)!=block(b,c)) cached=0;
            twins[b*w+a]=cached;
        }
        return cached;
    }

    // Сравниваем только назначенные строки. В них порядок неразличимых
    // столбцов не влияет на результат. Ищем самую раннюю разную пару.
    int prefix(const std::vector<int> &p, int depth) const {
        for (int i=0;i<depth;++i) {
            int row=n, cmp=0;
            for (int j=i+1;j<w && row!=0;++j) {
                auto &a=block(p[i],p[j]), &b=block(best[i],best[j]);
                if (&a==&b) continue;
                auto [x,y]=std::mismatch(a.begin(),a.end(),b.begin(),b.end());
                int u=x==a.end()?n*n:*x, v=y==b.end()?n*n:*y;
                int r=std::min(u,v)/n;
                if (r<row) { row=r; cmp=u<v?-1:1; }
            }
            if (cmp) return cmp;
        }
        return 0;
    }

    void visit(const std::vector<int> &p, const std::vector<int> &ends, int pos, U weight) {
        if (pos==w) {
            int cmp=prefix(p,w);
            if (cmp<0) { best=p; multiplicity=weight; }
            else if (!cmp) multiplicity+=weight;
            return;
        }
        std::vector<int> heads, count;
        for (int i=pos;i<ends.front();++i) {
            int t=0;
            while (t<int(heads.size()) && !interchangeable(p[heads[t]],p[i])) ++t;
            if (t==int(heads.size())) { heads.push_back(i); count.push_back(1); }
            else ++count[t];
        }
        for (int t=0;t<int(heads.size());++t) {
            auto next=p;
            std::swap(next[pos],next[heads[t]]);
            int a=next[pos], first=pos+1;
            std::vector<int> split;
            for (int last:ends) {
                if (last<=first) continue;
                std::sort(next.begin()+first,next.begin()+last,[&](int b,int c){
                    return compare_row(block(a,b),block(a,c))<0;
                });
                for (int i=first+1;i<last;++i)
                    if (block(a,next[i-1])!=block(a,next[i])) split.push_back(i);
                split.push_back(last);
                first=last;
            }
            if (prefix(next,pos+1)<=0)
                visit(next,split,pos+1,w<=20 ? weight*count[t] : 1);
        }
    }

public:
    WheelCanon(int n,int w,const Edges &edges):
        n(n),w(w),blocks(w*w),twins(w*w,-1),best(w) {
        for (auto [u,v]:edges) {
            blocks[(u/n)*w+v/n].push_back((u%n)*n+v%n);
            blocks[(v/n)*w+u/n].push_back((v%n)*n+u%n);
        }
        for (auto &b:blocks) std::sort(b.begin(),b.end());
    }
    Canon run(const Edges &edges) {
        std::iota(best.begin(),best.end(),0);
        auto p=best;
        visit(p,{w},0,1);
        for (int i=0;i<w;++i) p[best[i]]=i;
        Edges image;
        image.reserve(edges.size());
        for (auto [u,v]:edges) {
            int a=p[u/n]*n+u%n, b=p[v/n]*n+v%n;
            image.emplace_back(std::min(a,b),std::max(a,b));
        }
        std::sort(image.begin(),image.end());
        return {std::move(image),multiplicity};
    }
};

inline Canon canonical(int n, int w, const Edges &sorted) {
    if (w==1) return dihedral(n,sorted);
    if (auto c=matching_canon(n,w,sorted); c.stabilizer) return c;
    if (w==2) {
        Edges image;
        image.reserve(sorted.size());
        for (auto [u,v]:sorted) image.emplace_back(v-n,u+n);
        std::sort(image.begin(),image.end());
        if (image<sorted) return {std::move(image),1};
        return {sorted,1+U(image==sorted)};
    }
    return WheelCanon(n,w,sorted).run(sorted);
}
} // namespace exact
