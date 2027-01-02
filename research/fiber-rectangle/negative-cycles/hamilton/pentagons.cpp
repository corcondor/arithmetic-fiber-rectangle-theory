// Enumerate all isomorphism classes through order ten, and verify local
// pentagon certificates without consulting a rank test to construct them.
#include "small_graphs.hpp"
#include <cstdlib>
#include <map>

struct Rank5 {
    U row[64]{};
    int dim=0;
    void add(U v) {
        while(v) {
            int i=__builtin_ctzll(v);
            if(!row[i]) {row[i]=v; ++dim; return;}
            v^=row[i];
        }
    }
};
using Cert=vector<U>;
struct Count5 {
    long long good=0,bip=0,tri=0,two=0,four=0,critical=0,rankfail=0;
    map<int,long long> lossmin;
};
struct Audit5 {
    Graph g;
    int n, all;
    explicit Audit5(int m,U edges):g(m,edges),n(m),all(g.vertices()){}
    bool adj(int x,int y) const {return (g.N[x]>>y)&1;}
    U pent(int a,int b,int c,int d,int e) const {
        assert(count((1<<a)|(1<<b)|(1<<c)|(1<<d)|(1<<e))==5);
        assert(adj(a,b)&&adj(b,c)&&adj(c,d)&&adj(d,e)&&adj(e,a));
        return edge(a,b)|edge(b,c)|edge(c,d)|edge(d,e)|edge(e,a);
    }
    static U check(const Cert& t,int k) {
        assert(int(t.size())==k);
        U val=0;
        for(int i=0;i<k;++i){
            for(int j=0;j<i;++j)assert(t[i]!=t[j]);
            val^=t[i];
        }
        return val;
    }
    bool path3(int a,int b,int outside,int &x,int &y) const {
        for(int t=outside&g.N[a];t;t&=t-1){
            x=bit(t);
            int v=outside&g.N[b]&g.N[x];
            if(v){y=bit(v);return true;}
        }
        return false;
    }
    Cert two(int a,int b,int c,int d) const {
        int out=all^((1<<a)|(1<<b)|(1<<c)|(1<<d));
        for(int i=0;i<2;++i) {
            int x,y;
            if(path3(a,c,out,x,y))
                return {pent(a,x,y,c,b),pent(a,x,y,c,d)};
            int w=out&g.N[a]&g.N[c];
            if(adj(b,d)&&w)
                return {pent(a,b,d,c,bit(w)),pent(a,d,b,c,bit(w))};
            swap(a,b);swap(c,d);
        }
        return {};
    }
    Cert square(int a,int b,int c,int d,bool local) const {
        Cert r=two(a,b,c,d);
        if(!r.empty())return r;
        int out=all^((1<<a)|(1<<b)|(1<<c)|(1<<d));
        if(local)assert(g.N[a]==g.N[c] && g.N[b]==g.N[d]);
        else for(int i=0;i<4;++i){
            int t=g.N[a]&g.N[b]&out;
            if(t){
                int x=bit(t);
                auto sol=triangle(a,b,x);
                sol.push_back(pent(a,x,b,c,d));
                return sol;
            }
            int u=a;a=b;b=c;c=d;d=u;
        }
        for(int i=0;i<2;++i){
            for(int v=g.N[a]&g.N[c]&out;v;v&=v-1){
                int w=bit(v);
                if(local && g.N[w]==g.N[b]) continue;
                auto p=two(a,b,c,w),q=two(a,d,c,w);
                if(p.empty() || q.empty()){assert(!local);continue;}
                p.insert(p.end(),q.begin(),q.end());
                return p;
            }
            swap(a,b);swap(c,d);
        }
        assert(false);return {};
    }
    Cert triangle(int a,int b,int c) const {
        int out=all^((1<<a)|(1<<b)|(1<<c));
        for(int i=0;i<3;++i) {
            for(int X=out&g.N[a];X;X&=X-1)
            for(int Y=out&g.N[b]&g.N[bit(X)];Y;Y&=Y-1){
                int x=bit(X),y=bit(Y);
                Cert p=two(a,x,y,b);
                if(!p.empty()){
                    p.push_back(pent(a,x,y,b,c));return p;
                }
                if(!adj(c,x)||!adj(c,y))continue;
                // Rim a,x,y,b. Omit each rim edge other than ab.
                return {pent(a,b,y,x,c), pent(x,a,b,y,c), pent(y,x,a,b,c)};
            }
            swap(a,b);swap(b,c);
        }
        int z=out&g.N[a]&g.N[b]&g.N[c];
        if(count(z)>=2){
            int x=bit(z),y=bit(z&(z-1));
            return {pent(a,x,c,y,b),pent(b,x,a,y,c),pent(c,x,b,y,a)};
        }
        // A vertex w with three internally disjoint arms to a,b,c.
        for(int W=out;W;W&=W-1){
            int w=bit(W),v=out&g.N[w];
            for(int X=v&g.N[a];X;X&=X-1)
            for(int Y=v&g.N[b]&~(1<<bit(X));Y;Y&=Y-1){
                int x=bit(X),y=bit(Y);
                int Z=v&g.N[c]&~((1<<x)|(1<<y));
                if(Z){
                    int u=bit(Z);
                    return {pent(a,x,w,y,b),pent(b,y,w,u,c),pent(c,u,w,x,a)};
                }
            }
        }
        assert(false);return {};
    }
    void run(U edges, Count5 &r) const {
        int md=n, co=n;
        for(int a=0;a<n;++a){
            md=min(md,count(g.N[a]));
            for(int b=0;b<a;++b)if(!adj(a,b))co=min(co,count(g.N[a]&g.N[b]));
        }
        if(co<3 && md<n/2)return;
        // These graphs have diameter at most two. Their cycle rank is m-n+1.
        Rank5 space;
        U first=0;
        int target=__builtin_popcountll(edges)-n+1;
        for(int a=0;a<n && space.dim<target;++a){
            int later=all^((1<<(a+1))-1);
            for(int B=g.N[a]&later;B;B&=B-1){
                int b=bit(B),out=later^(1<<b);
                for(int C=g.N[b]&out;C;C&=C-1){
                    int c=bit(C),rest=out^(1<<c);
                    for(int D=g.N[c]&rest;D;D&=D-1){
                        int d=bit(D);
                        for(int E=g.N[d]&g.N[a]&(rest^(1<<d));E;E&=E-1){
                            int e=bit(E);
                            if(b>e)continue;
                            U p=pent(a,b,c,d,e);
                            if(!first)first=p;
                            space.add(p);
                        }
                    }
                }
            }
        }
        if(md==n/2 && first) {
            ++r.critical;
            if(space.dim!=target){
                ++r.rankfail;
                ++r.lossmin[target-space.dim];
#ifdef REPORT_MORE
                if(r.rankfail<=4)cout<<"critical example "<<n<<" "<<edges<<" loss "<<target-space.dim<<endl;
#endif
            }
        }
        // Condition B requires at least ten vertices.
        if(co<3 && (n<10 || md<n/2))return;
        if(!first) {
            int X=g.N[0],Y=all^X;
            for(int i=0;i<n;++i)assert(g.N[i]==((X>>i&1)?Y:X));
            ++r.bip;return;
        }
        ++r.good;assert(space.dim==target);
        for(int a=0;a<n;++a)for(int b=a+1;b<n;++b)if(adj(a,b)){
            for(int c=b+1;c<n;++c)if(adj(a,c)&&adj(b,c)){
                assert(check(triangle(a,b,c),3)==(edge(a,b)|edge(b,c)|edge(c,a)));
                ++r.tri;
            }
            for(int c=a+1;c<n;++c)if(adj(b,c))
            for(int d=b+1;d<n;++d)if(adj(c,d)&&adj(d,a)){
                auto sol=square(a,b,c,d,co>=3);
                int k=sol.size()==2?2:4;
                assert(check(sol,k)==(edge(a,b)|edge(b,c)|edge(c,d)|edge(d,a)));
                if(k==2)++r.two;else ++r.four;
            }
        }
    }
};
int main(int argc,char **argv){
    int last=argc>1?atoi(argv[1]):10;
    assert(last>=5 && last<=10);
    const int expected[]={0,1,2,4,11,34,156,1044,12346,274668,12005168};
    vector<U> prev{0};
    for(int n=2;n<=last;++n){
        unordered_set<U> pool;
        for(U id:prev) {
            Graph h(n-1,id);
            int d=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)<d)continue;
                Graph g=h.add(s);
                if(g.maxdeg()==count(s))pool.insert(g.canonical());
            }
        }
        assert(pool.size()==unsigned(expected[n]));
        prev.assign(pool.begin(),pool.end());
        unordered_set<U>().swap(pool);
        sort(prev.begin(),prev.end());
        if(n<5)continue;
        Count5 r;
        for(U id:prev)Audit5(n,id).run(id,r);
        cout<<"n "<<n<<" total "<<prev.size()<<" span "<<r.good<<" complete bipartite "<<r.bip
            <<" triangles "<<r.tri<<" two "<<r.two<<" four "<<r.four<<endl;
        cout<<"delta=floor(n/2) with pentagon "<<r.critical<<" rank losses "<<r.rankfail;
        for(auto [l,k]:r.lossmin)cout<<" (loss "<<l<<": "<<k<<")";
        cout<<endl;
    }
}
