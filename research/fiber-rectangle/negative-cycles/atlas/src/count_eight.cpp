// Standalone exact computation for ordinary graphs on <= 8 vertices.
// Build with g++ -O3 -std=c++17 count_eight.cpp -o count_eight
// Do not define NDEBUG. No list of graphs or isomorphism library is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using U=uint32_t;
using A=array<int,8>;
constexpr int pc(unsigned v){return __builtin_popcount(v);}
constexpr int lo(unsigned v){return __builtin_ctz(v);}
int ix(int i,int j){return i*(i-1)/2+j;} // i>j
A graph(int n,U x){
    A a{};
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(x>>ix(i,j)&1) {
        a[i]|=1<<j;a[j]|=1<<i;
    }
    return a;
}
// Only permutations respecting a vertex invariant are needed to canonicalize.
// Among the vertices with tied invariants, use every possible order.
U canonical(int n,const A& a){
    A p{},key{};
    iota(p.begin(),p.end(),0);
    for(int i=0;i<n;i++){
        key[i]=64*pc(a[i]);
        for(int t=a[i];t;t&=t-1)key[i]+=pc(a[lo(t)]);
    }
    sort(p.begin(),p.begin()+n,[&](int u,int v){
        return key[u]!=key[v]?key[u]<key[v]:u<v;
    });
    // Old and new labels give the same set of candidate encodings.
    U best=~0u;
    auto search=[&](auto &&f,int i)->void{
        if(i==n){
            U bits=0;
            for(int j=1;j<n;j++)for(int k=0;k<j;k++)
                bits|=U((a[p[j]]>>p[k])&1)<<ix(j,k);
            best=min(best,bits);return;
        }
        int j=i+1;
        while(j<n&&key[p[i]]==key[p[j]])j++;
        do{f(f,j);}while(next_permutation(p.begin()+i,p.begin()+j));
    };
    search(search,0);
    return best;
}
// Every graph can be formed by adjoining a minimum-degree vertex.
// After deleting it, at least one labeling of the remaining graph is in g.
set<U> extend(int n,const set<U>& g){
    set<U> h;
    for(U x:g)for(int m=0;m<(1<<(n-1));m++){
        U y=x|(U(m)<<ix(n-1,0));
        A a=graph(n,y);
        bool keep=true;
        for(int i=0;i<n-1;i++)if(pc(a[i])<pc(m))keep=false;
        if(keep)h.insert(canonical(n,a));
    }
    return h;
}
using PF=array<int,32>;
using Cyc=array<int,9>;
using Key=pair<PF,Cyc>;
Key profile(int n,U x){
    A a=graph(n,x);
    int path[256]={},forest[256][5]={};
    PF P{};Cyc Z{};
    // Grow ordered paths one vertex at a time. A cycle is closed only at
    // its least vertex. Both orientations are still counted at this stage.
    auto go=[&](auto&& f,int s,int t,int mask)->void{
        if(s!=t){
            path[mask]++;
            if(pc(mask)>=3&&s==lo(mask)&&(a[t]>>s&1))Z[pc(mask)]++;
        }
        for(int b=a[t]&~mask;b;b&=b-1)f(f,s,lo(b),mask|(b&-b));
    };
    for(int s=0;s<n;s++)go(go,s,s,1<<s);
    for(int &r:Z){assert(r%2==0);r/=2;}
    for(int &r:path){assert(r%2==0);r/=2;}
    // Separate the path containing the least covered vertex. A forest with
    // p nontrivial paths and k edges has exactly k+p covered vertices.
    forest[0][0]=1;
    for(int s=1;s<1<<n;s++){
        int t=s&(s-1);
        for(int u=t;u;u=(u-1)&t){
            int v=(s&-s)|u;
            for(int p=1;p<=pc(s)/2;p++)
                forest[s][p]+=path[v]*forest[s^v][p-1];
        }
        for(int p=1;p<=pc(s)/2;p++)P[(pc(s)-p)*4+p-1]+=forest[s][p];
    }
    return {P,Z};
}
bool prime_graph(int n,U x){
    A a=graph(n,x);
    for(int s=1;s<(1<<n)-1;s++)if(pc(s)>1){
        bool module=true;
        for(int i=0;i<n;i++)if(!(s>>i&1)&&(a[i]&s)&&(a[i]&s)!=s)module=false;
        if(module)return false;
    }
    return true;
}
void describe(int n,U x){
    cout<<"graph "<<x<<" edges";
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
        if(x>>ix(j,i)&1)cout<<" "<<i<<j;
    cout<<"\n";
}
int main(){
    int expected[]={1,1,2,4,11,34,156,1044,12346};
    set<U> reps{0};
    for(int n=1;n<=8;n++){
        reps=extend(n,reps);
        assert(int(reps.size())==expected[n]);
        map<Key,vector<U>> groups;
        map<PF,int> forests;
        for(U x:reps){
            Key k=profile(n,x);
            groups[k].push_back(x);
            ++forests[k.first];
        }
        int max_f=0,pairs_f=0,pairs=0,max_b=0;
        for(auto &g:forests){
            max_f=max(max_f,g.second);
            pairs_f+=g.second*(g.second-1)/2;
        }
        for(auto &[t,v]:groups){
            int k=int(v.size());
            max_b=max(max_b,k);
            pairs+=k*(k-1)/2;
            if(k<2)continue;
            assert(k==2&&n==8);
            for(U x:v){assert(prime_graph(n,x));describe(n,x);}
            cout<<"cycles";
            for(int j=3;j<=n;j++)cout<<" "<<t.second[j];
            cout<<"\nforests";
            for(int p=1;p<=4;p++)for(int i=p;i<=n-p;i++)
                cout<<" "<<i<<","<<p<<"="<<t.first[4*i+p-1];
            cout<<"\n";
        }
        cout<<"n "<<n<<" graphs "<<reps.size()<<" PF "<<forests.size()
            <<" pairs "<<pairs_f<<" max "<<max_f<<" PF+cycles "<<groups.size()
            <<" pairs "<<pairs<<" max "<<max_b<<"\n";
        assert(pairs==(n==8?4:0));
    }
    cout<<"PASS\n";
}
