#pragma once
#include "exact_canon.hpp"

namespace exact {
using Rows=std::array<U,64>;
inline U bit(int v) { return U{1}<<v; }
inline U low(int size) { return size==64 ? ~U{} : bit(size)-1; }
inline int first(U set) { return std::countr_zero(set); }
inline int pop(U &set) {
    int v=first(set);
    set &= set-1;
    return v;
}
inline void join(Rows &a,int u,int v) { a[u]|=bit(v); a[v]|=bit(u); }
inline void erase(Rows &a,int u,int v) { a[u]&=~bit(v); a[v]&=~bit(u); }
inline U neighbors(const Rows &a, U mask) {
    U result=0;
    while (mask) result|=a[pop(mask)];
    return result;
}

inline Edges pairs(const Rows &a,int size) {
    Edges out;
    for (int u=0;u<size;u++) {
        U row=a[u]&~low(u+1);
        while (row) out.emplace_back(u,pop(row));
    }
    return out;
}

// -1, если превышен порог или есть недостижимая пара. Для порога 2
// замкнутые шары строятся одним объединением масок соседей.
inline int diameter(const Rows &a,int size,int bound) {
    int answer=0;
    U full=low(size);
    for (int s=0;s<size;++s) {
        U seen=a[s]|bit(s), front=a[s];
        int dist=1;
        while (seen!=full) {
            if (dist>=bound || !front) return -1;
            front=neighbors(a,front)&~seen;
            seen|=front;
            ++dist;
        }
        answer=std::max(answer,dist);
    }
    return answer<=bound ? answer : -1;
}

struct Problem {
    int n,k,w,l,size,degree,quota;
    Rows base{}, allowed{};
    Problem(int n,int k,int w,int l,Edges h): n(n),k(k),w(w),l(l) {
        require(n>=4 && n<=64 && w>=1 && w<=64/n, "Для точного поиска нужны N ≥ 4, W ≥ 1 и NW ≤ 64");
        size=n*w;
        require(k>=3 && k<n && n*k%2==0, "Недопустимая степень колеса или нечётное NK");
        if (w==1) require(l==0 && h.empty(), "На I требуются L=0 и пустой список хорд");
        else require(l>=1 && l<=size-n && size*l%2==0, "Недопустимая внешняя квота или нечётное NWL");
        degree=k+l;
        quota=w==1 ? k-2 : l;
        normalize(n,1,h);
        for (int offset=0;offset<size;offset+=n) {
            for (int i=0;i<n;++i) join(base,offset+i,offset+(i+1)%n);
            for (auto [u,v]:h) join(base,offset+u,offset+v);
        }
        for (int i=0;i<size;++i) {
            if (w>1) require(std::popcount(base[i])==k, "Хорды фиксированного H не выполняют квоты");
            U forbidden=w==1? base[i]|bit(i) : low(n)<<(i/n*n);
            allowed[i]=low(size)&~forbidden;
        }
    }

    // Необходимые условия для t=2 из §4 записки 02. Расход на возвраты
    // и на перекрытия замкнутых окрестностей оценивается независимо.
    bool two_possible() const {
        if (w==1) return true;
        int far=0, overlap=k+1;
        for (int i=0;i<n;++i) {
            U closed=base[i]|bit(i);
            far=std::max(far,n-std::popcount(closed|neighbors(base,base[i])));
            for (int j=0;j<i;++j)
                overlap=std::min(overlap,std::popcount(closed&(base[j]|bit(j))));
        }
        int q=l/(w-1), r=l%(w-1);
        int h=std::max(l+far,(w-1)*q*q+r*(2*q+1));
        if (far>l*(l-1) || size-n>l*(1+2*k)+l*l-h) return false;
        auto gain=[&](int c) {
            int f=c ? std::min(n,k+1+(c-1)*(k+1-overlap)) : 0;
            return 2*f-c-c*c;
        };
        return size-n<=l*l+(w-1-r)*gain(q)+r*gain(q+1);
    }
    int lower() const {
        int d=1,count=1+degree,sphere=degree;
        while (count<size) {
            sphere*=degree-1;
            count+=sphere;
            ++d;
        }
        return d==2 && !two_possible() ? 3 : d;
    }
};
} // namespace exact
