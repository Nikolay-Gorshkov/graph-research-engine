// Degree five, a fixed cycle and all antipodal edges. Assign whole neighbour sets.
// Every distinct pair of rows must be symmetric and must cover the corresponding
// pair of vertices in <=2 steps. No solver dependencies or symmetry breaking.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = std::uint32_t;
using Count = std::uint64_t;
constexpr Mask bit(int i) { return Mask(1)<<i; }
constexpr int MaxN=24;
struct Domain {
    std::array<Count,3> word{};
    void add(int i) { word[i/64]|=Count(1)<<(i%64); }
    int size() const { return std::popcount(word[0])+std::popcount(word[1])+std::popcount(word[2]); }
    bool any() const { return word[0] || word[1] || word[2]; }
    Domain operator&(const Domain& other) const {
        return {{word[0]&other.word[0],word[1]&other.word[1],word[2]&other.word[2]}};
    }
    int take() {
        for (int j=0;j<3;++j) if (word[j]) {
            int k=std::countr_zero(word[j]);
            word[j]&=word[j]-1;
            return 64*j+k;
        }
        throw std::logic_error("empty domain");
    }
};
using Domains=std::array<Domain,MaxN>;
using Bounds=std::array<int,MaxN>;
struct Allowed {
    // At most c units of extra coverage of a single pair, c=0,...,4.
    std::array<Domain,5> upto{};
};
struct Model {
    int n,m,limit;
    std::array<Mask,MaxN> base{}, chosen{};
    std::vector<Mask> sets[MaxN];
    std::vector<std::array<Allowed,MaxN>> table[MaxN];
    Domains root{};
    Count calls=0,trials=0,dead=0,spent=0;
    explicit Model(int order): n(order),m(n/2),limit(24-n) {
        if (n<18 || n>24 || n%2) throw std::invalid_argument("domain");
        for (int i=0;i<n;++i) {
            base[i]=bit((i+n-1)%n)|bit((i+1)%n)|bit((i+m)%n);
            Mask forbid=base[i]|bit(i);
            for (int x=0;x<n;++x) for (int y=0;y<x;++y) {
                if (forbid&(bit(x)|bit(y))) continue;
                root[i].add(int(sets[i].size()));
                sets[i].push_back(base[i]|bit(x)|bit(y));
            }
            table[i].resize(sets[i].size());
        }
        for (int i=0;i<n;++i) for (int a=0;a<root[i].size();++a) {
            Mask x=sets[i][a];
            for (int j=0;j<n;++j) if (i!=j) {
                Allowed& ok=table[i][a][j];
                for (int b=0;b<root[j].size();++b) {
                    Mask y=sets[j][b];
                    if (bool(x&bit(j))!=bool(y&bit(i))) continue;
                    int c=cost(i,x,j,y);
                    if (c<0 || c>limit) continue;
                    for (int k=c;k<=4;++k) ok.upto[k].add(b);
                }
            }
        }
    }
    int cost(int i,Mask x,int j,Mask y) const {
        int direct=bool(x&bit(j));
        int repeat=std::abs(i-j)==m-1 || std::abs(i-j)==m+1;
        return direct+std::popcount(x&y)-1-repeat;
    }
    bool search(const Domains& domains, const Bounds& spare, Mask free) {
        ++calls;
        if (!free) {
            for (int i=0;i<n;++i) if (spare[i]!=0) throw std::logic_error("row sum");
            return true;
        }
        int i=-1, size=999;
        for (int j=0;j<n;++j) if (free&bit(j)) {
            int s=domains[j].size();
            if (s<size) {size=s;i=j;}
        }
        auto choices=domains[i];
        while (choices.any()) {
            int number=choices.take();
            ++trials;
            Bounds budget=spare;
            Mask x=sets[i][number];
            bool ok=true;
            // Each assigned pair has a known cost. The unassigned vertices have
            // individual nonnegative costs, so overdrawing a row is impossible.
            for (int j=0;j<n;++j) if (!(free&bit(j))) {
                int c=cost(i,x,j,chosen[j]);
                if (c<0) throw std::logic_error("uncovered pair in filtered domain");
                budget[i]-=c; budget[j]-=c;
                if (budget[i]<0 || budget[j]<0) { ok=false; break; }
            }
            if (!ok) {++spent;continue;}
            Mask next=free^bit(i);
            Domains narrowed{};
            Bounds minimum{};
            int lower=0;
            const auto& row=table[i][number];
            for (int j=0;j<n;++j) if (next&bit(j)) {
                narrowed[j]=domains[j]&row[j].upto[std::min(budget[i],4)];
                if (!narrowed[j].any()) { ok=false; break; }
                int c=0;
                while (!(narrowed[j]&row[j].upto[c]).any()) ++c;
                minimum[j]=c;
                lower+=c;
                if (lower>budget[i]) {ok=false;break;}
            }
            if (!ok) {++dead;continue;}
            for (int j=0;j<n;++j) if (next&bit(j))
                narrowed[j]=narrowed[j]&row[j].upto[std::min(4,budget[i]-lower+minimum[j])];
            chosen[i]=x;
            if (search(narrowed,budget,next)) return true;
        }
        return false;
    }
    void run() {
        Bounds spare{};
        spare.fill(limit);
        bool result=search(root,spare,bit(n)-1);
        std::cout<<"{\"n\":"<<n<<",\"row_options\":"<<root[0].size()
                 <<",\"feasible\":"<<(result?"true":"false")<<",\"nodes\":"<<calls
                 <<",\"trials\":"<<trials<<",\"over_budget\":"<<spent
                 <<",\"empty_or_minimum\":"<<dead<<",\"rows\":[";
        if (result) for (int i=0;i<n;++i) std::cout<<(i?",":"")<<chosen[i];
        std::cout<<"]}"<<std::endl;
    }
};
int main(int argc,char** argv) {
    for (int i=1;i<argc;++i) Model(std::stoi(argv[i])).run();
}
