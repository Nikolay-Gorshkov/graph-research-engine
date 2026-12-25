#pragma once
#include "search_graph.hpp"

namespace gre::search {
// Координаты слоёв z=a*x и y. В них переход из первого слоя
// во второй прибавляет s, обратный вычитает s. Сдвиг обоих
// слоёв на одну и ту же величину сохраняет все расстояния.
class Cyclic {
    int n;
    Word full;
    struct Unit {
        int a;
        Word inside, both, required;
    };

    Word rotate(Word set,int k) const {
        return ((set << k) & full) | (set >> (n-k));
    }
    Word sum(Word a,Word b) const {
        if (std::popcount(a) > std::popcount(b)) std::swap(a,b);
        Word result = 0;
        for (; a && result != full; a &= a-1)
            result |= rotate(b,std::countr_zero(a));
        return result;
    }
    Word product(Word set, int a) const {
        Word result = 0;
        for (; set; set &= set-1)
            result |= bit((a*std::countr_zero(set))%n);
        return result;
    }
    bool check_roots(Word left, Word right, Word shifts, Word neg, int t) const {
        for (int root = 0; root < 2; ++root) {
            Word x = !root, y = root;
            for (int i = 0; i < t && (x & y) != full; ++i) {
                Word x1 = sum(x,left) | sum(y,neg);
                Word y1 = sum(y,right) | sum(x,shifts);
                x = x1;
                y = y1;
            }
            if ((x & y) != full) return false;
        }
        return true;
    }

public:
    explicit Cyclic(int n) : n(n), full(bit(n)-1) {}
    Edges find(const Edges& chords, int l, int target, Word limit) const {
        Graph h(n,chords);
        for (int i = 0; i < n; ++i) h.add(i,(i+1)%n);
        check(h.rows[0].size() >= 3, "Не хватает хорд");
        for (int i = 1; i < n; ++i)
            check(h.adj[i] == rotate(h.adj[0],i), "Аффинному поиску нужен циркулянт");
        if (!limit || (target == 1 && (l < n || int(h.rows[0].size()) < n-1))) return {};
        const Word right = h.adj[0] | Word{1};
        const Word right2 = sum(right,right);
        std::vector<Unit> units;
        for (int a = 1; a < n; ++a) if (std::gcd(a,n) == 1) {
            Word left = product(right,a);
            units.push_back({a,left,left | right, full & ~(right2 & product(right2,a))});
        }

        // Для любого непустого S сдвиг второго слоя позволяет включить 0.
        // Внутри учтены только добавки S-S. Между слоями получаем
        // S + (U ∪ aU), для обратного направления ровно его отрицание.
        for (int m = 1; m <= l; ++m) {
            std::vector<int> s(m);
            std::iota(s.begin(),s.end(),0);
            while (true) {
                Word shifts = 0, neg = 0;
                for (int d : s) {
                    shifts |= bit(d);
                    neg |= bit((n-d)%n);
                }
                Word diff = target == 2 ? sum(shifts,neg) : 0;
                for (auto [a,left,both,required] : units) {
                    if (!limit) return {};
                    --limit;
                    bool good = target == 2 ?
                        (!(required & ~diff) && sum(shifts,both) == full) :
                        check_roots(left,right,shifts,neg,target);
                    if (good) {
                        for (int d = 0; int(s.size()) < l; ++d)
                            if (!(shifts & bit(d))) s.push_back(d);
                        Edges out;
                        out.reserve(n*l);
                        for (int x = 0; x < n; ++x) for (int d : s)
                            out.emplace_back(x,n+(a*x+d)%n);
                        std::sort(out.begin(),out.end());
                        return out;
                    }
                }
                int i = m-1;
                while (i > 0 && s[i] == n-m+i) --i;
                if (!i) break;
                ++s[i];
                for (int j = i+1; j < m; ++j) s[j] = s[j-1]+1;
            }
        }
        return {};
    }
};

inline Edges affine(int n, const Edges& chords, int l, int target, Word limit) {
    check(n >= 4 && n <= 63 && l >= 1 && l <= n && target > 0,
          "Аффинный поиск требует 4 ≤ N ≤ 63, 1 ≤ L ≤ N, target > 0");
    return Cyclic(n).find(chords,l,target,limit);
}
}
