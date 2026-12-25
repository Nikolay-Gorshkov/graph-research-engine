// Small-instance executable reading of Algorithms 1 and 2, separate from GRE.
// Input records are N K W L D COUNT, where W=1,L=0 designates the wheel.
// D and COUNT are used only for the final comparison in main().
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Mask=uint32_t;
using List=vector<pair<int,int>>;
constexpr int limit=24;
Mask at(int i){return Mask(1)<<i;}
struct Search{
    int n,w,order,quota;
    array<Mask,limit> adj{},permitted{};
    array<int,limit> b{};
    vector<vector<int>> maps;
    List chosen;
    set<List> winners;
    long long leaves=0,connected=0;
    int best=limit+1;
    void change(int i,int j){
        adj[i]^=at(j);
        adj[j]^=at(i);
    }
    Search(int n,int w,int quota,const List& fixed):n(n),w(w),order(n*w),quota(quota){
        assert(order<=limit);
        for(int a=0;a<w;a++){
            for(int i=0;i<n;++i)change(a*n+i,a*n+(i+1)%n);
            for(auto [i,j]:fixed)change(a*n+i,a*n+j);
        }
        for(int i=0;i<order;i++){
            b[i]=quota;
            for(int j=0;j<order;j++)
                if(i!=j && !(adj[i]&at(j)) && (w==1 || i/n!=j/n)) permitted[i]|=at(j);
        }
        vector<int> p(order);
        if(w==1){
            for(int s:{1,-1})for(int a=0;a<n;a++){
                for(int i=0;i<n;i++)p[i]=(n+a+s*i)%n;
                maps.push_back(p);
            }
        }else{
            vector<int> perm(w); iota(perm.begin(),perm.end(),0);
            do{
                for(int i=0;i<order;i++)p[i]=n*perm[i/n]+i%n;
                maps.push_back(p);
            }while(next_permutation(perm.begin(),perm.end()));
        }
    }
    List canonical() const {
        List ans,temp;
        for(auto& p:maps){
            temp.clear();
            for(auto [i,j]:chosen)temp.push_back(minmax(p[i],p[j]));
            sort(temp.begin(),temp.end());
            if(ans.empty()||temp<ans)ans=temp;
        }
        return ans;
    }
    int diameter()const{
        int d=0;
        for(int root=0;root<order;root++){
            Mask seen=at(root),layer=seen;
            int k=0;
            while(seen!=at(order)-1){
                Mask next=0;
                for(Mask u=layer;u;u&=u-1)next|=adj[__builtin_ctz(u)];
                layer=next&~seen;
                if(!layer)return -1;
                seen|=layer;
                k++;
            }
            d=max(d,k);
        }
        return d;
    }
    void addset(int i,Mask allowed,int left,Mask open){
        if(!left){visit(open&~at(i));return;}
        for(Mask m=allowed;m&&__builtin_popcount(m)>=left;m&=m-1){
            int j=__builtin_ctz(m);
            chosen.emplace_back(i,j);
            change(i,j);
            b[i]--;b[j]--;
            addset(i,m&(m-1),left-1,b[j]?open:open&~at(j));
            b[i]++;b[j]++;
            change(i,j);
            chosen.pop_back();
        }
    }
    void visit(Mask open){
        if(!open){
            leaves++;
            int d=diameter();
            if(d<0)return;
            connected++;
            if(d<best){best=d;winners.clear();}
            if(d==best)winners.insert(canonical());
            return;
        }
        int i=-1;uint64_t fewest=UINT64_MAX;
        Mask options=0;
        for(Mask bits=open;bits;bits&=bits-1){
            int v=__builtin_ctz(bits);
            Mask U=(permitted[v]&open)&~adj[v];
            int a=__builtin_popcount(U);
            if(a<b[v])return;
            uint64_t count=1;
            for(int j=1;j<=b[v];j++)count=count*(a+1-j)/j;
            if(count<fewest){i=v;options=U;fewest=count;}
        }
        assert(i>=0&&b[i]>0);
        addset(i,options,b[i],open);
    }
    void run(){visit(at(order)-1);}
};
int main(){
    map<pair<int,int>,set<List>> wheels;
    cout<<"n,k,w,l,parents,leaves,connected,diameter,classes\n";
    int n,k,w,l,expected;
    long long expected_count;
    while(cin>>n>>k>>w>>l>>expected>>expected_count){
        pair<int,int> key={n,k};
        long long leaves=0,connected=0,classes=0;
        int d=limit+1;
        size_t parents=0;
        if(w==1){
            assert(n>=4&&k>=3&&k<n&&n*k%2==0&&l==0);
            Search h(n,1,k-2,{});
            h.run();
            d=h.best;leaves=h.leaves;connected=h.connected;classes=h.winners.size();
            wheels[key]=std::move(h.winners);
        }else{
            assert(w>=2&&l>=1&&l<=n*(w-1)&&n*w*l%2==0);
            assert(wheels.count(key)&&!wheels.at(key).empty());
            parents=wheels.at(key).size();
            for(auto& wheel:wheels.at(key)){
                Search c(n,w,l,wheel);c.run();
                leaves+=c.leaves;connected+=c.connected;
                if(c.best<d){d=c.best;classes=0;}
                if(c.best==d)classes+=c.winners.size();
            }
        }
        cout<<n<<","<<k<<","<<w<<","<<l<<","<<parents<<","<<leaves<<","<<connected<<","<<d<<","<<classes<<endl;
        assert(d==expected && classes==expected_count);
        if(n==8&&k==3&&w==1)assert(leaves==31);
        if(n==6&&k==3&&w==2&&l==1)assert(leaves==2*720);
        if(n==6&&k==3&&w==3&&l==1)assert(leaves==2*1728000LL);
    }
    assert(cin.eof());
}
