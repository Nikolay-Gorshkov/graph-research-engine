#pragma once
#include "exact_graph.hpp"
#include <chrono>
#include <string>

namespace exact {
struct Options {
    bool symmetry=true, anchor=true, prune=true, all=false;
    U node_limit=0;
    int anchor_length=0;
};
struct Counters {
    U nodes=0, leaves=0, quota=0, bound=0, symmetry=0;
    U distance=0, parity=0, repeated=0, forced=0, roots=0;
    U pruned() const { return quota+bound+symmetry+distance+parity+repeated; }
};
struct Position {
    Rows chosen{}, free{};
    std::array<unsigned char,64> rem{};
    U live=0;
    int opened=1;

    U available(int u) const { return free[u]&live; }

    // Обе остаточные квоты положительны. Закрытая вершина исчезает
    // сразу из всех списков кандидатов благодаря пересечению с live.
    void take(int u,int v,U &dirty) {
        join(chosen,u,v);
        erase(free,u,v);
        dirty|=bit(u)|bit(v);
        for (int x:{u,v}) if (!--rem[x]) {
            live&=~bit(x);
            dirty|=free[x];
        }
    }

    bool propagate(U dirty,U &forced) {
        while ((dirty&=live)!=0) {
            int u=pop(dirty);
            U candidates=available(u);
            int b=std::popcount(candidates);
            if (b<rem[u]) return false;
            if (b==rem[u]) {
                forced+=b;
                while (candidates) take(u,pop(candidates),dirty);
            }
        }
        return true;
    }

    bool even_components() const {
        U unseen=live;
        while (unseen) {
            U visit=bit(first(unseen));
            int sum=0;
            while (visit) {
                int u=pop(visit);
                sum+=rem[u];
                unseen&=~bit(u);
                visit|=free[u]&unseen;
            }
            if (sum%2) return false;
        }
        return true;
    }
};

struct Frame {
    Position pos;
    int pivot=-1, last=-1;
    U remaining=0;
};
struct Permutation {
    std::array<int,64> orig{}, image{};
    void invert(int size) {
        for (int i=0;i<size;++i) image[orig[i]]=i;
    }
};

class Engine {
    const Problem &p;
    const Options opt;
    bool anchored, rooted, matching;
    int ell, min_ell, initial; // ell=0 для единственного корня без якоря
    std::vector<Permutation> maps;
    std::vector<Frame> stack;

    // Порядок обхода зависит только от графа и квот. Снижение порога
    // после контрольной точки не меняет смысл уже выбранных ветвей.
    void prepare_maps() {
        if (!opt.symmetry) return;
        if (p.w==1) {
            for (int r=0;r<p.n;++r) for (int d:{-1,1}) {
                if (r==0 && d==1) continue;
                Permutation g;
                for (int i=0;i<p.n;++i) g.orig[i]=(r+d*i+p.n)%p.n;
                g.invert(p.size);
                maps.push_back(g);
            }
        } else if (!rooted) {
            // Отдельные транспозиции дают лишь раннее отсечение.
            // Для W>2 в листе выполняется независимый полный канон.
            for (int a=0;a<p.w-1;++a) {
                Permutation g;
                for (int i=0;i<p.size;++i)
                    g.orig[i]=i+(i/p.n==a ? p.n : i/p.n==a+1 ? -p.n : 0);
                g.invert(p.size);
                maps.push_back(g);
            }
        }
    }

    bool root_minimal(const Position &s) const {
        // Известная начальная часть слова первого корня. Как только
        // очередной партнёр с одной из сторон не задан, сравнение отложено.
        int prefix=s.live ? first(s.live) : p.size;
        for (int root=1;root<s.opened;++root) {
            if (!s.chosen[root*p.n]) continue;
            std::array<int,16> order{}, rank;
            std::fill_n(rank.begin(),p.w,-1);
            rank[root]=0;
            order[0]=root;
            int next=1;
            for (int i=0;i<prefix && i/p.n<next;++i) {
                U a=s.chosen[order[i/p.n]*p.n+i%p.n];
                if (!a) break;
                int partner=first(a), b=partner/p.n;
                if (rank[b]<0) {
                    rank[b]=next;
                    order[next++]=b;
                }
                int left=first(s.chosen[i]), right=rank[b]*p.n+partner%p.n;
                if (right<left) return false;
                if (right>left) break;
            }
        }
        return true;
    }

    bool prefix_minimal(const Position &s) const {
        if (rooted) return root_minimal(s);
        for (auto &g: maps) {
            auto &a=g.orig;
            // При якоре сравниваемся только с образами, в которых якорь
            // тоже уже включён. С общим минимумом D_N сравниваем на выходе.
            if (anchored && !(s.chosen[a[0]]&bit(a[ell]))) continue;
            if (matching) {
                for (int i=0;i<p.size;++i) {
                    if (!s.chosen[i] || !s.chosen[a[i]]) break;
                    int u=first(s.chosen[i]), v=g.image[first(s.chosen[a[i]])];
                    if (u>v) return false;
                    if (u<v) break;
                }
                continue;
            }
            bool stop=false;
            for (int u=0;u<p.size && !stop;++u) {
                U row=p.allowed[u]&~low(u+1);
                while (row) {
                    int v=pop(row), x=a[u], y=a[v];
                    if ((x==u && y==v) || (x==v && y==u)) continue;
                    bool left=s.chosen[u]&bit(v), right=s.chosen[x]&bit(y);
                    bool unknown_l=s.live&bit(u) && (s.available(u)&bit(v));
                    bool unknown_r=s.live&bit(x) && (s.available(x)&bit(y));
                    if (unknown_l || unknown_r) { stop=true; break; }
                    if (left!=right) {
                        if (right) return false;
                        stop=true;
                        break;
                    }
                }
            }
        }
        return true;
    }

    bool begin(Position &s) const {
        s={};
        s.live=low(p.size);
        s.free=p.allowed;
        std::fill_n(s.rem.begin(),p.size,p.quota);
        if (anchored) {
            for (int i=0;i<p.n;++i) for (int j=i+1;j<p.n;++j)
                if (arc(p.n,i,j)>ell) erase(s.free,i,j);
            U dirty=0;
            s.take(0,ell,dirty);
        }
        return matching || s.propagate(s.live,counts.forced);
    }

    static U binom(int b,int r) {
        static constexpr auto table=[]{
            std::array<Rows,64> a{};
            for (int i=0;i<64;++i) {
                a[i][0]=a[i][i]=1;
                for (int j=1;j<i;++j) a[i][j]=a[i-1][j]+a[i-1][j-1];
            }
            return a;
        }();
        return table[b][r];
    }

    void choose(Frame &f) const {
        const auto &s=f.pos;
        U live=s.live;
        if (rooted) {
            f.pivot=first(live);
            if (f.pivot>=s.opened*p.n) return; // завершена компонента до открытия всех копий
            f.remaining=s.available(f.pivot)&low(std::min(p.size,(s.opened+1)*p.n));
            return;
        }
        U best=~U{};
        while (live) {
            int u=pop(live);
            U row=s.available(u);
            int b=std::popcount(row);
            U cost=matching ? b : binom(b,s.rem[u]);
            if (cost<best) {
                best=cost;
                f.pivot=u;
                f.remaining=row;
                if (cost<=1) break;
            }
        }
        if (!matching) {
            // Ранее пропущенные соседи будут запрещены. Если оставшихся
            // меньше квоты, такой выбор первого соседа заведомо невозможен.
            for (int j=1;j<s.rem[f.pivot];++j)
                f.remaining&=~bit(63-std::countl_zero(f.remaining));
        }
    }

    bool extend(Frame &f,int v,Position &s) const {
        int u=f.pivot;
        f.last=v;
        f.remaining&=~low(v+1);
        s=f.pos;
        if (matching) {
            s.live&=~(bit(u)|bit(v));
            join(s.chosen,u,v);
            if (rooted && v/p.n==s.opened) ++s.opened;
            return true;
        }
        U dirty=s.available(u)&low(v);
        U earlier=dirty;
        while (earlier) erase(s.free,u,pop(earlier));
        s.take(u,v,dirty);
        return s.propagate(dirty,counts.forced);
    }

    bool feasible(const Position &s) {
        if (!opt.prune) return true;
        if ((!matching || std::popcount(s.live)<=12) && !s.even_components()) {
            ++counts.parity;
            return false;
        }
        if (2*p.degree>=p.size-1 || ceiling>6) return true;
        Rows maybe{}, known{};
        for (int i=0;i<p.size;++i) {
            known[i]=p.base[i]|s.chosen[i];
            maybe[i]=known[i]|((s.live&bit(i)) ? s.available(i) : 0);
        }
        if (ceiling==2) {
            int budget=1+p.degree*p.degree-p.size;
            for (int i=0;i<p.size;++i) {
                if ((bit(i)|maybe[i]|neighbors(maybe,maybe[i]))!=low(p.size)) {
                    ++counts.distance;
                    return false;
                }
                if (budget<=p.degree*2) {
                    int paths=1;
                    U endpoints=known[i]|bit(i), row=known[i];
                    while (row) {
                        U second=known[pop(row)];
                        paths+=std::popcount(second); // 1 прямой + deg-1 без возврата
                        endpoints|=second;
                    }
                    if (paths-std::popcount(endpoints)>budget) {
                        ++counts.repeated;
                        return false;
                    }
                }
            }
        } else if (diameter(maybe,p.size,ceiling)<0) {
            ++counts.distance;
            return false;
        }
        return true;
    }

    void leaf(const Position &s) {
        ++counts.leaves;
        int d=p.degree==p.size-1 ? 1 : 2;
        if (2*p.degree<p.size-1) {
            Rows a{};
            for (int i=0;i<p.size;++i) a[i]=p.base[i]|s.chosen[i];
            d=diameter(a,p.size,ceiling);
        }
        if (d<0 || d>ceiling) { ++counts.distance; return; }
        Edges e=pairs(s.chosen,p.size);
        if (!opt.symmetry || anchored || (p.w>2 && !rooted)) {
            auto c=canonical(p.n,p.w,e);
            if (!anchored && e!=c.edges) { ++counts.symmetry; return; }
            e=std::move(c.edges);
        }
        if (!opt.all && d<ceiling) {
            solutions.clear();
            ceiling=d;
        }
        solutions.emplace_back(d,std::move(e));
    }

    void visit(Position &s) {
        if (opt.symmetry && !prefix_minimal(s)) { ++counts.symmetry; return; }
        if (!s.live) { leaf(s); return; }
        if (!feasible(s)) return;
        auto &f=stack.emplace_back();
        f.pos=s;
        choose(f);
        if (!f.remaining) {
            ++counts.quota;
            stack.pop_back();
        }
    }

    void advance() {
        ++counts.nodes;
        Position s;
        if (stack.empty()) {
            ++counts.roots;
            if (anchored && ell*ceiling<p.n/2) {
                ++counts.bound;
                ell=min_ell-1;
                return;
            }
            if (begin(s)) visit(s);
            else ++counts.quota;
        } else {
            auto &parent=stack.back();
            if (extend(parent,first(parent.remaining),s)) visit(s);
            else ++counts.quota;
        }
        while (!stack.empty() && !stack.back().remaining) stack.pop_back();
        if (stack.empty()) --ell;
    }

    // Версия + параметры + режимы + H включены в контрольную сумму.
    // Данные одного уровня занимают один байт, все маски пересоздаются.
    U checksum(const std::string &bytes) const {
        U hash=14695981039346656037ULL;
        auto add=[&](U x){ hash=(hash^x)*1099511628211ULL; };
        add(p.n); add(p.k); add(p.w); add(p.l);
        add(opt.symmetry); add(opt.anchor); add(opt.prune); add(opt.all);
        // При нуле сохраняем побайтную совместимость со старым EX01.
        // Часть дерева имеет свою область, даже если длина в кадре та же.
        if (opt.anchor_length) add(opt.anchor_length);
        for (U row:p.base) add(row);
        for (unsigned char c:bytes) add(c);
        return hash;
    }

    void restore(const std::string &bytes) {
        constexpr auto invalid="Повреждённая или несовместимая контрольная точка exact";
        if (bytes.empty()) return;
        require(bytes.size()>=15 && bytes.size()<=std::size_t(15+p.size*p.quota/2) &&
                bytes.compare(0,4,"EX01")==0,invalid);
        std::size_t end=bytes.size()-8;
        U check=checksum(bytes.substr(0,end));
        for (int i=0;i<8;++i) require(static_cast<unsigned char>(bytes[end+i])==((check>>(8*i))&255),invalid);
        ell=bytes[4];
        require(ell>=min_ell && ell<=(anchored?p.n/2:0) &&
                (!opt.anchor_length || ell==opt.anchor_length),invalid);
        require(initial<=bytes[5],"Чтобы повысить порог exact, начните новый поиск");
        ceiling=std::min(ceiling,int(bytes[6]));
        if (end==7) return;
        Position s;
        require(begin(s),invalid);
        for (std::size_t i=7;i<end;++i) {
            require(s.live,invalid);
            Frame &f=stack.emplace_back();
            f.pos=s;
            choose(f);
            int v=bytes[i]-1;
            if (v<0) require(v==-1 && i+1==end,invalid);
            else {
                require(v<64 && (f.remaining&bit(v)),invalid);
                bool ok=extend(f,v,s);
                require(ok || i+1==end,invalid);
            }
        }
        require(stack.back().remaining,invalid);
        counts={};
    }

public:
    mutable Counters counts;
    int ceiling;
    std::vector<std::pair<int,Edges>> solutions;
    Engine(const Problem &p,int threshold,Options options,const std::string &state):
        p(p),opt(options),anchored(opt.symmetry && opt.anchor && p.w==1),
        rooted(opt.symmetry && p.l==1),matching(p.quota==1),
        ell(anchored ? p.n/2 : 0),min_ell(anchored ? (p.k+1)/2 : 0),
        initial(std::min(p.size,threshold)),ceiling(initial) {
        require(threshold>=1,"Порог диаметра должен быть положительным");
        if (opt.anchor_length) {
            require(anchored,"anchor_length требует W=1, symmetry=True и anchor=True");
            require(opt.anchor_length>=min_ell && opt.anchor_length<=ell,
                    "Для длины якоря требуется ⌈K/2⌉ ≤ anchor_length ≤ ⌊N/2⌋");
            ell=min_ell=opt.anchor_length;
        }
        stack.reserve(1+p.size*p.quota/2);
        prepare_maps();
        restore(state);
    }
    bool done() const { return ell<min_ell; }
    void run(int ms,int limit) {
        require(ms>=0 && limit>0,"Нужны ms ≥ 0 и limit > 0");
        auto deadline=std::chrono::steady_clock::now()+std::chrono::milliseconds(ms);
        if (opt.prune && ceiling<p.lower()) {
            ++counts.nodes;
            ++counts.bound;
            ell=min_ell-1;
            return;
        }
        while (!done() && int(solutions.size())<limit) {
            advance();
            if (opt.node_limit && counts.nodes>=opt.node_limit) break;
            if ((!ms || (counts.nodes&15)==0) && std::chrono::steady_clock::now()>=deadline) break;
        }
    }
    std::string save() const {
        if (done()) return {};
        std::string bytes="EX01";
        bytes+=char(ell);
        bytes+=char(initial);
        bytes+=char(ceiling);
        for (auto &f:stack) bytes+=char(f.last+1);
        U check=checksum(bytes);
        for (int i=0;i<8;++i) bytes+=char(check>>(8*i));
        return bytes;
    }
};
} // namespace exact
