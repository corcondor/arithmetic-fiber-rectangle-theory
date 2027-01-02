// C++17. Unlabelled dense simple graphs via complements of bounded degree.
// Cycles are undirected. Only the span of differences is used for the tests.
#include "small_graphs.hpp"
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
