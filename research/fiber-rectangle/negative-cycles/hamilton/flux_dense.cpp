// C++17. Integral differences of directed Hamilton cycles, orders 3 to 11.
// All operations on rows are integral. Assertions must be enabled.
#include "small_graphs.hpp"
#include <map>
#include <numeric>
#include <utility>
#ifdef NDEBUG
#error This verification requires assertions
#endif
using I=long long;
constexpr int W=M*(M-1)/2;
using Row=array<I,W>;
struct LargeIntermediate{};
void take(I& x,I q,I y){
    // The three inputs have absolute values below 2^30.
    x-=q*y;
    if(abs(x)>=(I(1)<<30))throw LargeIntermediate{};
}
struct Module{
    Row r[W]{};
    int n,rank=0;
    explicit Module(int d):n(d){}
    static I nearest(I x,I y){
        return (x+(x<0?-1:1)*(abs(y)/2))/y;
    }
    void reduce(){
        // Remove the pivot column from earlier rows up to a least residue.
        for(int i=0;i<n;++i)if(r[i][i]){
            for(int j=0;j<i;++j)if(r[j][i]){
                I q=nearest(r[j][i],r[i][i]);
                if(q)for(int k=i;k<n;++k)take(r[j][k],q,r[i][k]);
            }
        }
    }
    void add(Row a){
        bool changed=false;
        for(int i=0;i<n;++i){
            if(!a[i])continue;
            if(!r[i][i]){
                r[i]=a;
                ++rank;
                reduce();
                return;
            }
            Row& b=r[i];
            for(;;){
                I q=nearest(a[i],b[i]);
                for(int j=i;j<n;++j)take(a[j],q,b[j]);
                if(!a[i])break;
                a.swap(b);
                changed=true;
            }
        }
        if(changed)reduce();
    }
    bool full() const {
        if(rank!=n)return false;
        int twos=0;
        for(int i=0;i<n;++i){
            I v=abs(r[i][i]);
            if(v==2)++twos;
            else if(v!=1)return false;
        }
        return twos==1;
    }
    // For the small exceptions diagonalise by unimodular operations.
    // Coprime diagonal factors merge into one cyclic factor.
    I cyclic_order(){
        assert(rank==n);
        I total=1;
        for(int k=0;k<n;++k){
            int a=-1,b=-1;
            for(int i=k;i<n;++i)for(int j=k;j<n;++j)
                if(r[i][j] && (a<0||abs(r[i][j])<abs(r[a][b])))a=i,b=j;
            assert(a>=0);
            r[k].swap(r[a]);
            for(int i=0;i<n;++i)swap(r[i][k],r[i][b]);
            for(;;){
                int i=k+1;
                for(;i<n;++i)if(r[i][k]){
                    I q=r[i][k]/r[k][k];
                    for(int j=k;j<n;++j)take(r[i][j],q,r[k][j]);
                    if(r[i][k]){r[i].swap(r[k]);break;}
                }
                if(i<n)continue;
                int j=k+1;
                for(;j<n;++j)if(r[k][j]){
                    I q=r[k][j]/r[k][k];
                    for(i=k;i<n;++i)take(r[i][j],q,r[i][k]);
                    if(r[k][j]){
                        for(i=k;i<n;++i)swap(r[i][k],r[i][j]);
                        break;
                    }
                }
                if(j==n)break;
            }
            I m=abs(r[k][k]);
            assert(m && gcd(m,total)==1 && total<(I(1)<<30));
            total*=m;
        }
        return total;
    }
};
struct Check{
    int n,all,adj[M]{},idx[M][M]{},d=0;
    Row base{};
    bool first=true;
    explicit Check(int n_,U missing):n(n_),all((1<<n)-1){
        int p[M];
        iota(p,p+n,0);
        for(int i=0;i<n;++i)for(int j=0;j<i;++j){
            if(missing&edge(i,j))continue;
            adj[i]|=1<<j;
            adj[j]|=1<<i;
            if(p[i]==p[j]){
                idx[i][j]=++d;idx[j][i]=-d;
            }else{
                int was=p[i];
                for(int k=0;k<n;++k)if(p[k]==was)p[k]=p[j];
            }
        }
        for(int i=1;i<n;++i)assert(p[i]==p[0]);
        assert(d==n*(n-1)/2-__builtin_popcountll(missing)-n+1);
    }
    void edge_in(Row& v,int a,int b,int s)const{
        int pos=idx[a][b];
        if(pos)v[abs(pos)-1]+=pos>0?s:-s;
    }
    bool read(const Row& x,Module& L){
        Row delta{};
        if(first){
            first=false;
            base=x;
            for(int j=0;j<d;++j)delta[j]=2*x[j];
        }else{
            for(int j=0;j<d;++j)delta[j]=x[j]-base[j];
        }
        L.add(delta);
        return L.full();
    }
    bool dfs(Row& v,Module& L,int u,int unused){
        if(!unused){
            if(!(adj[u]&1))return false;
            edge_in(v,u,0,1);
            bool done=read(v,L);
            edge_in(v,u,0,-1);
            return done;
        }
        for(int t=unused&adj[u];t;t&=t-1){
            int w=bit(t);
            edge_in(v,u,w,1);
            if(dfs(v,L,w,unused^(1<<w)))return true;
            edge_in(v,u,w,-1);
        }
        return false;
    }
    I index(uint32_t state){
        Module L(d);
        // Early certificates are actual tours. The fallback is exhaustive.
        auto next=[&](){
            state^=state<<13;state^=state>>17;state^=state<<5;
            return state;
        };
        if(n>=8)for(int trial=0;trial<650;++trial){
            Row v{};
            int u=0,unused=all^1;
            while(unused){
                int t=unused&adj[u];
                if(!t)break;
                int z=next()%count(t);
                while(z-->0)t&=t-1;
                int w=bit(t);
                edge_in(v,u,w,1);
                u=w;
                unused^=1<<w;
            }
            if(unused||!(adj[u]&1))continue;
            edge_in(v,u,0,1);
            if(read(v,L))return 2;
        }
        Row v{};
        if(dfs(v,L,0,all^1))return 2;
        return L.cyclic_order();
    }
};
bool maximal(const Graph& f,int d){
    int small=0;
    for(int i=0;i<f.n;++i)if(count(f.N[i])<d)small|=1<<i;
    for(int s=small;s;s&=s-1){
        int i=bit(s);
        if((small^(1<<i))&~f.N[i])return false;
    }
    return true;
}
vector<U> hosts(int n,int cap,bool minimal){
    vector<U> prev{0};
    for(int j=2;j<=n;++j){
        unordered_set<U> pool;
        for(U id:prev){
            Graph h(j-1,id);
            int lo=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)<lo||count(s)>cap)continue;
                Graph g=h.add(s);
                if(g.maxdeg()!=count(s))continue;
                if(j==n&&minimal&&!maximal(g,cap))continue;
                pool.insert(g.canonical());
            }
        }
        prev.assign(pool.begin(),pool.end());
        sort(prev.begin(),prev.end());
    }
    return prev;
}
int main(int argc,char**){
    for(int n=3;n<=11;++n){
        int cap=n-2-n/2;
        bool minimal=n>=8;
        auto h=hosts(n,cap,minimal);
        map<I,int> hist;
        int retries=0;
        for(U id:h){
            if(argc>1){cout<<n<<" "<<id<<"\n";continue;}
            I q=0;
            // Discard an entire partial certificate before a large integer
            // could be used in multiplication. Vary only the order of tours.
            for(uint32_t trial=0;!q;++trial){
                assert(trial<100);
                try{q=Check(n,id).index(9322537u+trial*2017u);}
                catch(const LargeIntermediate&){++retries;}
            }
            if(q!=2)cout<<"  exception n "<<n<<" missing "<<__builtin_popcountll(id)
                       <<" complement "<<id<<" cyclic order "<<q<<endl;
            ++hist[q];
        }
        if(argc>1)continue;
        cout<<"n "<<n<<(minimal?" minimal ":" all ")<<h.size()<<" retries "<<retries<<" | index:count";
        for(auto p:hist)cout<<" "<<p.first<<":"<<p.second;
        cout<<endl;
    }
}
