#pragma once
#include "exact_graph.hpp"
#include <map>

namespace exact {
// Проверка малых областей независимо от порядка построения, якоря,
// канонизатора и отсечений по расстояниям основного поиска.
class Burnside {
    struct Orbit {
        Edges pairs;
        std::vector<std::pair<int,int>> incidence;
    };
    const Problem &p;
    const int limit;
    Rows graph;
    std::array<int,64> need{}, available{};
    std::vector<Orbit> orbits;

    // Обход очередью, без битового фронта основного алгоритма.
    bool within() const {
        for (int u=0;u<p.size;++u) {
            std::array<int,64> dist, queue;
            std::fill_n(dist.begin(),p.size,-1);
            dist[u]=0;
            queue[0]=u;
            int head=0,tail=1;
            while (head<tail) {
                int i=queue[head++];
                if (dist[i]>=limit) break;
                U row=graph[i];
                while (row) {
                    int j=pop(row);
                    if (dist[j]!=-1) continue;
                    dist[j]=dist[i]+1;
                    queue[tail++]=j;
                }
            }
            if (tail<p.size) return false;
            if (limit>=p.size-1) break; // достаточно проверки связности
        }
        return true;
    }

    U count(std::size_t idx) {
        if (++nodes>50'000'000)
            throw std::length_error("Превышен бюджет независимого контроля Бёрнсайда (50 млн узлов)");
        if (idx==orbits.size()) return within();
        const auto &orbit=orbits[idx];
        bool yes=true,no=true;
        for (auto [u,d]:orbit.incidence) {
            available[u]-=d;
            yes &= need[u]>=d;
            no &= need[u]<=available[u];
        }
        U result=no ? count(idx+1) : 0;
        if (yes) {
            for (auto [u,d]:orbit.incidence) need[u]-=d;
            for (auto [i,j]:orbit.pairs) join(graph,i,j);
            result+=count(idx+1);
            for (auto [i,j]:orbit.pairs) erase(graph,i,j);
            for (auto [u,d]:orbit.incidence) need[u]+=d;
        }
        for (auto [u,d]:orbit.incidence) available[u]+=d;
        return result;
    }

    U fixed(const std::array<int,64> &g) {
        Rows left=p.allowed;
        orbits.clear();
        for (int u=0;u<p.size;++u) {
            need[u]=p.quota;
            available[u]=std::popcount(p.allowed[u]);
            while (left[u]) {
                int i=u,j=first(left[u]);
                Orbit &o=orbits.emplace_back();
                std::array<int,64> multiplicity{};
                while (left[i]&bit(j)) {
                    erase(left,i,j);
                    o.pairs.emplace_back(i,j);
                    ++multiplicity[i];
                    ++multiplicity[j];
                    i=g[i];
                    j=g[j];
                }
                for (int k=0;k<p.size;++k)
                    if (multiplicity[k]) o.incidence.emplace_back(k,multiplicity[k]);
            }
        }
        return count(0);
    }

public:
    U nodes=0;
    Burnside(const Problem &p,int threshold):
        p(p),limit(threshold ? threshold : p.size),graph(p.base) {
        require(threshold>=0 && p.w<=8,"Для контроля Бёрнсайда нужны ceiling ≥ 0 и W ≤ 8");
    }

    std::vector<U> run() {
        std::vector<U> result;
        std::array<int,64> g{};
        if (p.w==1) {
            for (int d:{1,-1}) for (int r=0;r<p.n;++r) {
                for (int i=0;i<p.n;++i) g[i]=(r+d*i+p.n)%p.n;
                result.push_back(fixed(g));
            }
        } else {
            // Сопряжённые перестановки копий имеют равное число неподвижных
            // наборов. Выдаём по одному элементу результата на каждую перестановку.
            std::vector<int> perm(p.w);
            std::iota(perm.begin(),perm.end(),0);
            std::map<std::vector<int>,U> memo;
            do {
                std::vector<int> type(p.w+1);
                U unvisited=low(p.w);
                while (unvisited) {
                    int i=first(unvisited),length=0;
                    while (unvisited&bit(i)) {
                        ++length;
                        unvisited&=~bit(i);
                        i=perm[i];
                    }
                    ++type[length];
                }
                if (!memo.contains(type)) {
                    for (int i=0;i<p.size;++i) g[i]=perm[i/p.n]*p.n+i%p.n;
                    memo[type]=fixed(g);
                }
                result.push_back(memo[type]);
            } while (std::next_permutation(perm.begin(),perm.end()));
        }
        return result;
    }
};
} // namespace exact
