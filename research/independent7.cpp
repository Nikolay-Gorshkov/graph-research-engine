// Независимая проверка для семи слоёв. Формат ответа совпадает с results/seven.csv.
// Собственные разбиения на тройки, порядок построения матриц и критерий по шарам.
// Стандарт C++20. Для запуска и сравнения см. check_seven.py.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>

using namespace std;
using Word = uint64_t;
using Labels = array<int,7>;
using Local = array<unsigned,6>;
using Counts = array<int,7>;
using Matrix = array<Labels,7>;
constexpr Word pos(int u) { return Word(1)<<u; }
constexpr Word block(int a) { return Word(63) << (6*a); }

// Выбираем неименованное разбиение на тройки, включив 0 в первую тройку.
// Используем все рёбра разреза для Q, две клики и произвольную биекцию для P.
vector<Local> choices(bool prism) {
    set<Local> variants;
    for (unsigned x=1; x<64; x+=2) {
        if (popcount(x)!=3) continue;
        vector<int> a,b;
        for (int i=0;i<6;++i) ((x>>i)&1 ? a:b).push_back(i);
        do {
            Local z{};
            for(int i=0;i<3;i++) {
                z[a[i]]=prism ? x|(1u<<b[i]) : (63^x)|(1u<<a[i]);
                z[b[i]]=prism ? (63^x)|(1u<<a[i]) : x|(1u<<b[i]);
            }
            variants.insert(z);
        } while (prism && next_permutation(b.begin(),b.end()));
    }
    assert(variants.size()==(prism?60:10));
    return {variants.begin(),variants.end()};
}
struct Check {
    array<int,42> partner{};
    array<Word,42> within{},across{},balls{};
    struct Pattern { array<Word,6> inside, outside; };
    vector<Pattern> layouts[7];
    Labels order{};
    Counts passed{};
    explicit Check(const Matrix &m){
        Labels taken{};
        for(int a=0;a<7;a++) for(int b=a+1;b<7;b++)
            for(int e=0; e<m[a][b]; e++) {
                int u=6*a+taken[a]++, v=6*b+taken[b]++;
                partner[u]=v; partner[v]=u;
            }
        for(int a=0;a<7;a++){
            assert(taken[a]==6);
            Word outside=0;
            for(int i=6*a;i<6*a+6;i++) outside |= pos(partner[i]);
            for(int i=6*a;i<6*a+6;i++) {
                within[i]=block(a);
                across[i]=outside;
            }
        }
        for(int i=0;i<42;i++) refresh(i);
        iota(order.begin(), order.end(), 0);
        auto priority=[&](int a){return inner_product(m[a].begin(),m[a].end(),m[a].begin(),0);};
        stable_sort(order.begin(),order.end(),[&](int a,int b){return priority(a)>priority(b);});
    }
    // Каждый слой имеет диаметр <=2. Два внешних шага подряд дают возврат.
    // Одно внешнее ребро пути располагается до или после внутреннего.
    void refresh(int i){ balls[i]=block(i/6) | across[i] | within[partner[i]]; }
    bool cliques() const {
        for(int i=0;i<42;i++) for(int j=0;j<i;j++)
            if (!(balls[i]&balls[j])) return false;
        return true;
    }
    void prepare(const vector<Local>& opt){
        for(int a=0;a<7;a++)
            for(const auto &z:opt) {
                Pattern p{};
                for(int i=0;i<6;i++) {
                    p.inside[i]=Word(z[i])<<(6*a);
                    for(int j=0;j<6;j++)
                        if(z[i]&(1<<j)) p.outside[i]|=pos(partner[6*a+j]);
                }
                layouts[a].push_back(p);
            }
    }
    void set_layer(int start,const Pattern& p) {
        for(int i=0;i<6;i++){
            within[start+i]=p.inside[i]; across[start+i]=p.outside[i];
        }
        for(int i=start;i<start+6;i++) {refresh(i);refresh(partner[i]);}
    }
    // После замены слоя могут уменьшиться только шары в слое и у его партнёров.
    bool compatible(int start) const {
        for(int i=start;i<start+6;i++) {
            Word left=balls[i],right=balls[partner[i]];
            for(int j=0;j<42;j++)
                if(!(left&balls[j]) || !(right&balls[j])) return false;
        }
        return true;
    }
    void dfs(int depth){
        int a=order[depth], start=6*a;
        Pattern old{};
        for(int i=0;i<6;i++) {old.inside[i]=within[start+i]; old.outside[i]=across[start+i];}
        for(const auto& p:layouts[a]) {
            set_layer(start,p);
            if(!compatible(start)) continue;
            passed[depth]++;
            if(depth<6) dfs(depth+1);
            else assert(cliques());
        }
        set_layer(start,old);
    }
};
string repr(const Matrix& m,const Labels& order){
    string s;
    s.reserve(21);
    for(int u:order) {
        bool after=false;
        for(int v:order){
            if(after)s+=char('0'+m[u][v]);
            if(v==u)after=true;
        }
    }
    return s;
}
set<string> types;
int count_all=0, count_good=0;
void candidate(const Matrix& m){
    ++count_all;
    if(!Check(m).cliques())return;
    ++count_good;
    Labels p={0,1,2,3,4,5,6};
    string least=repr(m,p);
    do {
        // Только неубывающая первая строка может быть наименьшей.
        bool eligible=true;
        for(int j=2;j<7;j++) if(m[p[0]][p[j]]<m[p[0]][p[j-1]]){eligible=false;break;}
        if(eligible) least=min(least,repr(m,p));
    }while(next_permutation(p.begin(),p.end()));
    types.insert(least);
}
// Сначала определяем разбиение числа 6 на шесть неубывающих слагаемых.
// Потом заполняем нижний треугольник в обратном порядке из остатков столбцов.
void complete(Matrix& m,Labels r,int a,int b){
    if(a==1){if(r[1]==0)candidate(m);return;}
    if(b==0){if(!r[a])complete(m,r,a-1,a-2);return;}
    int rest=accumulate(r.begin()+1,r.begin()+b,0);
    for(int x=max(0,r[a]-rest);x<=min(r[a],r[b]);x++){
        m[a][b]=m[b][a]=x;
        auto nr=r;
        nr[a]-=x;nr[b]-=x;
        complete(m,nr,a,b-1);
    }
}
void partition_row(Matrix& m,int i,int left){
    if(i==7){
        if(left)return;
        Labels r{};
        for(int j=1;j<=6;j++)r[j]=6-m[0][j];
        complete(m,r,6,5);
        return;
    }
    for(int x=m[0][i-1];x*(7-i)<=left;x++) {
        m[0][i]=m[i][0]=x;
        partition_row(m,i+1,left-x);
    }
}
int main(){
    Matrix m{};
    partition_row(m,1,6);
    cerr<<count_all<<" "<<count_good<<" "<<types.size()<<'\n';
    cout<<"type,H,layer_order,s1,s2,s3,s4,s5,s6,s7\n";
    for(const string& name:types) {
        int j=0;
        for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)m[a][b]=m[b][a]=name[j++]-'0';
        for(bool prism:{true,false}){
            Check run(m);
            assert(run.cliques());
            run.prepare(choices(prism));
            run.dfs(0);
            cout<<name<<","<<(prism?'P':'Q')<<",";
            for(auto a:run.order)cout<<a;
            for(auto v:run.passed)cout<<","<<v;
            cout<<endl;
        }
    }
}
