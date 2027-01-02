// Smith data of differences of unoriented Hamilton cycles, simple graphs up to 9.
// Integer additions, swaps and signs only. The diagonal need not be in divisibility order.
#include "small_graphs.hpp"
#include <map>
#include <numeric>
#include <utility>
using I=long long;
constexpr int D=36;
using Row=array<I,D>;
inline void sub(I &a, I b, I q){
    // All three values are at most 2^30 in magnitude on entry. No overflow.
    a-=q*b;
    assert(abs(a)<(1LL<<30));
}
struct Lattice{
    Row R[D]{};
    U mask,ref=0;
    int m=0,piv[D]{},k=0;
    explicit Lattice(U id):mask(id),m(__builtin_popcountll(id)){}
    void add(U T){
        if(!ref){ ref=T; return; }
        Row a{};
        int j=0;
        for(U s=mask;s;s&=s-1) {
            U e=s&-s;
            a[j++]=bool(T&e)-int(bool(ref&e));
        }
        for(int i=0;i<m;++i){
            if(!a[i])continue;
            if(!piv[i]){
                piv[i]=++k;
                R[k-1]=a;
                return;
            }
            Row &b=R[piv[i]-1];
            for(;;){
                I q=a[i]/b[i];
                for(int h=i;h<m;++h)sub(a[h],b[h],q);
                if(!a[i])break;
                a.swap(b);
            }
        }
    }
    vector<I> diag(){
        vector<I> nonunit;
        for(int t=0;t<k;++t){
            int u=-1,v=-1;
            for(int i=t;i<k;++i)
                for(int j=t;j<m;++j)
                    if(R[i][j]&&(u<0||abs(R[i][j])<abs(R[u][v])))u=i,v=j;
            assert(u!=-1);
            R[u].swap(R[t]);
            for(int i=0;i<k;++i)swap(R[i][t],R[i][v]);
            for(;;){
                int i=t+1;
                for(;i<k;++i)if(R[i][t]){
                    I q=R[i][t]/R[t][t];
                    for(int j=t;j<m;++j)sub(R[i][j],R[t][j],q);
                    if(R[i][t]){R[i].swap(R[t]);break;}
                }
                if(i<k)continue;
                int j=t+1;
                for(;j<m;++j)if(R[t][j]){
                    I q=R[t][j]/R[t][t];
                    for(i=t;i<k;++i)sub(R[i][j],R[i][t],q);
                    if(R[t][j]){
                        for(i=t;i<k;++i)swap(R[i][t],R[i][j]);
                        break;
                    }
                }
                if(j==m)break;
            }
            assert(R[t][t]);
            if(abs(R[t][t])>1)nonunit.push_back(abs(R[t][t]));
        }
        sort(nonunit.begin(),nonunit.end());
        return nonunit;
    }
};
struct TourSet {
    Graph g;
    Lattice L;
    U in_all=~U(0),in_some=0;
    int h=0;
    explicit TourSet(int n,U mask):g(n,mask),L(mask){}
    void walk(int u,int start,int left,U used){
        if(!left){
            if(u>start&&(g.N[u]&1)){
                U t=used|edge(u,0);
                L.add(t);
                in_all&=t;in_some|=t;++h;
            }
            return;
        }
        for(int s=left&g.N[u];s;s&=s-1){
            int v=bit(s);
            walk(v,start,left^(1<<v),used|edge(u,v));
        }
    }
    bool enumerate(){
        for(int i=0;i<g.n;++i)if(count(g.N[i])<2)return false;
        for(int s=g.N[0];s;s&=s-1){
            int v=bit(s);
            walk(v,v,g.vertices()^1^(1<<v),edge(v,0));
        }
        return h>0;
    }
};
struct Entry {
    int n=0,free=0,full=0;
    U id=0,free_id=0;
    vector<U> first;
};
int main(int argc,char **argv){
    int last=argc>1?atoi(argv[1]):9;
    assert(last>=3 && last<=9);
    const unsigned totals[]={0,1,2,4,11,34,156,1044,12346,274668};
    vector<U> prev{0};
    for(int n=2;n<=last;++n){
        unordered_set<U> pool;
        for(U id:prev){
            Graph h(n-1,id);
            int d=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)<d)continue;
                Graph g=h.add(s);
                if(g.maxdeg()==count(s))pool.insert(g.canonical());
            }
        }
        assert(pool.size()==totals[n]);
        prev.assign(pool.begin(),pool.end());
        unordered_set<U>().swap(pool);
        sort(prev.begin(),prev.end());
        if(n<3)continue;
        int hosts=0;
        long long tours=0;
        map<vector<I>,Entry> M;
        for(U id:prev) {
            TourSet T(n,id);
            if(!T.enumerate())continue;
            ++hosts;tours+=T.h;
            auto delta=T.L.diag();
            if(delta.empty())continue;
            auto &e=M[delta];++e.n;
            if(e.first.size()<5)e.first.push_back(id);
            if(!e.id)e.id=id;
            if(T.in_some==id&&!T.in_all){
                if(!e.free_id)e.free_id=id;
                ++e.free;
            }
            if(T.L.k==T.L.m-n)++e.full;
        }
        cout<<"n "<<n<<" total "<<prev.size()<<" Hamiltonian "<<hosts<<" tours "<<tours<<endl;
        for(auto const &it:M){
            auto const &e=it.second;
            cout<<"  nonunit";
            for(I x:it.first)cout<<" "<<x;
            cout<<" count "<<e.n<<" variable "<<e.free<<" example "<<e.free_id
                <<" rational rank m-n "<<e.full<<" first";
            for(U f:e.first) cout<<" "<<f;
            cout<<endl;
        }
    }
}
