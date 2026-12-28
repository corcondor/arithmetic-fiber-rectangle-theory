// C++17. Unlabelled dense simple graphs via complements of bounded degree.
// Cycles are undirected. Only the span of differences is used for the tests.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_set>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int M = 11;
int count(int x){ return __builtin_popcount((unsigned)x); }
int bit(int x){ return __builtin_ctz((unsigned)x); }
U edge(int a, int b){
    if(a<b) swap(a,b);
    assert(a!=b);
    return U(1) << (a*(a-1)/2+b);
}
struct Graph {
    int n;
    int N[M]{};
    int vertices() const {return (1<<n)-1;}
    Graph(int m, U id): n(m) {
        for(int a=0;a<n;++a) for(int b=0;b<a;++b) if(id&edge(a,b)){
            N[a]|=1<<b;
            N[b]|=1<<a;
        }
    }
    int maxdeg() const {
        int d=0;
        for(int a=0;a<n;++a) d=max(d,count(N[a]));
        return d;
    }
    Graph add(int s) const {
        Graph g=*this;
        g.N[n]=s;
        for(int t=s;t;t&=t-1) g.N[bit(t)]|=1<<n;
        ++g.n;
        return g;
    }
    // The cells are ordered. Refine by counts into every cell, then
    // individualize a vertex of a smallest nonsingleton cell.
    using Cells=array<int,M>;
    U label(Cells c,int m) const {
        for(int i=0;i<m;++i) {
            bool changed=false;
            for(int j=0;j<m;++j) if(count(c[j])>=2) {
                int t[M+1]{}, kinds=0;
                for(int s=c[j];s;s&=s-1) {
                    int x=bit(s);
                    int &z=t[count(N[x]&c[i])];
                    if(!z) ++kinds;
                    z|=1<<x;
                }
                if(kinds==1) continue;
                for(int a=m-1;a>j;--a) c[a+kinds-1]=c[a];
                for(int z:t) if(z) c[j++]=z;
                m+=kinds-1;changed=true;
                break;
            }
            if(changed)i=-1;
        }
        if(m==n) {
            U id=0;
            for(int i=1;i<m;++i) for(int j=0;j<i;++j)
                if(N[bit(c[i])]&c[j]) id|=edge(i,j);
            return id;
        }
        int j=-1;
        for(int i=0;i<m;++i)
            if(count(c[i])>1 && (j<0 || count(c[i])<count(c[j]))) j=i;
        for(int i=m;i>j;--i)c[i]=c[i-1];
        U best=~U(0);
        int chosen=0, original=c[j];
        for(int s=original;s;s&=s-1) {
            int x=bit(s);
            bool same=false;
            for(int a=chosen;a;a&=a-1) {
                int y=bit(a);
                if(((N[x]^N[y])&~((1<<x)|(1<<y)))==0){same=true;break;}
            }
            if(same)continue; // their transposition preserves all current cells
            chosen|=1<<x;
            c[j]=1<<x; c[j+1]=original^c[j];
            best=min(best,label(c,m+1));
        }
        return best;
    }
    U canonical() const {return label({vertices()},1);}
};
struct Space {
    U pivot[64]{},base=0;
    int dim=0;
    void add(U x){
        if(!base){base=x;return;}
        x^=base;
        while(x){
            int i=__builtin_ctzll(x);
            if(!pivot[i]){pivot[i]=x;++dim;return;}
            x^=pivot[i];
        }
    }
};
struct Record {
    long long hosts=0,fail[M+1]{};
    U example[M+1]{};
    int loss[M+1]{};
};
void inspect(int n,U miss,Record &r) {
    Graph g(n,miss);
    int all=g.vertices();
    for(int i=0;i<n;++i)g.N[i]^=all^(1<<i);
    int target=n*(n-1)/2-__builtin_popcountll(miss)-n;
    ++r.hosts;
    Space W[M+1]{};
    // A deterministic supply of simple cycles can certify full rank early.
    // Any unresolved length is then enumerated completely, including failures.
    int end=n;
    if(n>=9){
        uint32_t seed=314159265u;
        auto next=[&](){
            seed^=seed<<13;seed^=seed>>17;seed^=seed<<5;
            return seed;
        };
        static int pick[1<<M][M];
        static bool init=false;
        if(!init){
            for(int s=1;s<(1<<M);++s){
                int k=0;
                for(int t=s;t;t&=t-1)pick[s][k++]=bit(t);
            }
            init=true;
        }
        for(int it=0;it<900 && end>=5;++it){
            int a=next()%n,x=a,free=all^(1<<a);
            U path=0;
            for(int j=2;j<=end;++j){
                int s=free&g.N[x];
                if(!s)break;
                int y=pick[s][next()%count(s)];
                path|=edge(x,y);free^=1<<y;x=y;
                if(j>=3 && W[j].dim!=target && (g.N[x]>>a&1))
                    W[j].add(path|edge(a,x));
            }
            while(end>=3 && W[end].dim==target)--end;
        }
    }
    auto walk=[&](auto&& go,int a,int b,int x,int free,int j,U path)->void{
        if(j>=3 && W[j].dim!=target && x>b && (g.N[x]>>a&1))
            W[j].add(path|edge(a,x));
        if(j>=end)return;
        for(int s=free&g.N[x];s;s&=s-1){
            int y=bit(s);
            go(go,a,b,y,free^(1<<y),j+1,path|edge(x,y));
        }
    };
    for(int a=0;a<n-2 && end>=3;++a){
        int free=all^((2<<a)-1);
        for(int s=free&g.N[a];s;s&=s-1){
            int b=bit(s);
            walk(walk,a,b,b,free^(1<<b),2,edge(a,b));
        }
    }
    for(int j=3;j<=n;++j){
        assert(W[j].base);
        assert(W[j].dim<=target);
        if(W[j].dim==target)continue;
        assert(j<=4);
        if(j==4)assert(n-1-Graph(n,miss).maxdeg()<=(2*n-2)/3);
        ++r.fail[j];
        if(r.loss[j]<target-W[j].dim){
            r.loss[j]=target-W[j].dim;
            r.example[j]=miss;
        }
    }
}
int main(int argc,char **argv){
    int last=argc>1?atoi(argv[1]):11;
    assert(4<=last && last<=M);
    int D=last-2-last/2;
    // An unlabelled graph is obtained from the preceding level by
    // re-inserting any one of its maximum-degree vertices.
    vector<U> prev{0};
    for(int n=2;n<=last;++n) {
        unordered_set<U> pool;
        for(U c:prev) {
            Graph h(n-1,c);
            int d=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)>D || count(s)<d)continue;
                Graph g=h.add(s);
                if(g.maxdeg()!=count(s))continue;
                pool.insert(g.canonical());
            }
        }
        prev.assign(pool.begin(),pool.end());
        sort(prev.begin(),prev.end());
        if(n<4)continue;
        Record r;
        for(U id:prev){
            Graph g(n,id);
            if(n-1-g.maxdeg()<=n/2)continue;
            inspect(n,id,r);
        }
        cout<<"n "<<n<<" hosts "<<r.hosts<<" failures at j=3,...,n";
        for(int j=3;j<=n;++j)cout<<" "<<r.fail[j];
        cout<<endl;
        for(int j=3;j<=n;++j)if(r.fail[j]){
            cout<<"j "<<j<<" maximal defect "<<r.loss[j]<<" complement "<<r.example[j]<<endl;
        }
    }
}
