// Generate all possible deleted graphs of order ten from order nine.
// Unlike transitions.cpp, this uses paths on complementary subsets and
// evaluates every possible neighborhood of the tenth vertex at once.
#include "small_graphs.hpp"
#include <set>
using namespace std;

constexpr int n = 9, lim = (1<<n), full = lim-1;
static U clique[lim], rowEdge[10];
static int hp[lim][n];
static U links[lim];

bool admits(U id) {
    // Two odd components require >=9 missing edges. Both have at
    // least three vertices, so the smaller contains a 3- or 5-cycle.
    if (__builtin_popcountll(id)>36) return false;
    int active=0;
    for(int i=0;i<=n;++i) {
        int d=__builtin_popcountll(id & rowEdge[i]);
        if(d>=2 && d<=6) active|=1<<i;
    }
    if(count(active)<6) return false;
    Graph g(n+1,id);
    int changed;
    do {
        changed=0;
        for(int b=active;b;b&=b-1) {
            int i=bit(b), d=count(g.N[i]&active);
            if(d<2 || count(active)-d-1<3) {
                active ^= 1<<i;
                changed=1;
            }
        }
    } while(changed);
    if(count(active)<6) return false;
    auto odd=[&](int mask){
        int left=mask;
        int col[10]{};
        while(left) {
            int start=bit(left), todo=1<<start;
            left ^= todo;
            col[start]=1;
            while(todo) {
                int u=bit(todo);
                todo ^= 1<<u;
                for(int v=g.N[u]&mask;v;v&=v-1) {
                    int w=bit(v);
                    if(!col[w]){
                        col[w]=-col[u];
                        todo |= 1<<w;
                        left ^= 1<<w;
                    } else if(col[w]==col[u]) return true;
                }
            }
        }
        return false;
    };
    for(int a=active;a;a=(a-1)&active) {
        if(count(a)!=3 && count(a)!=5) continue;
        int b=active^a;
        for(int s=a;s;s&=s-1)b&=~g.N[bit(s)];
        if(count(b)>=3 && odd(a) && odd(b))return true;
    }
    return false;
}

void extend(U id,set<U>& out) {
    Graph g(n,id);
    int need=0;
    for(int i=0;i<n;++i) {
        if(!g.N[i]) return;
        if(count(g.N[i])==1)need|=1<<i;
    }
    int d=g.maxdeg();
    if(d<=1) return;
    // hp[S][i] is the bit set of last vertices of all paths with
    // vertex set exactly S and first vertex i. Singletons are allowed.
    for(int s=1;s<lim;++s) for(int a=s;a;a&=a-1) {
        int i=bit(a), t=s^(1<<i), y=0;
        for(int q=g.N[i]&t;q;q&=q-1)y|=hp[t][bit(q)];
        hp[s][i]=t?y:s;
    }
    fill(links,links+lim,U(0));
    for(int i=0;i<n;++i)links[1<<i]=U(hp[full][i]) << 36;
    for(int s=1;s<lim;s+=2) {
        int t=full^s;
        for(int a=s;a;a&=a-1) {
            int i=bit(a), x=hp[s][i];
            if(!x)continue;
            for(int b=t;b;b&=b-1) {
                int j=bit(b), y=hp[t][j];
                if(y)links[(1<<i)|(1<<j)]|=clique[x|y]^clique[x]^clique[y];
            }
        }
    }
    // The new vertex is an endpoint, or it joins two disjoint paths.
    for(int i=1;i<lim;i*=2)
        for(int a=0;a<lim;a+=2*i)
            for(int j=0;j<i;++j)links[a+i+j]|=links[a+j];
    // Choose the new vertex to have maximum degree. Leaves must gain
    // one neighbor. The test above has no graph labelling assumptions.
    for(int s=need;;s=(s+1)|need){
        if(count(s)>=d && admits(links[s])){
            auto J=g.add(s);
            if(J.maxdeg()==count(s)) out.insert(J.canonical());
        }
        if(s==full)break;
    }
}

int main(){
    for(int a=0;a<=n;++a) for(int b=0;b<a;++b) {
        rowEdge[a]|=edge(a,b); rowEdge[b]|=edge(a,b);
        for(int s=0;s<lim;++s)
            if((s>>a&1)&&(s>>b&1))clique[s]|=edge(a,b);
    }
    vector<U> prev{0};
    const unsigned totals[]={0,1,2,4,11,34,156,1044,12346,274668};
    for(int j=2;j<=n;++j) {
        unordered_set<U> pool;
        for(U id:prev) {
            Graph h(j-1,id);
            int d=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)<d)continue;
                Graph g=h.add(s);
                if(g.maxdeg()==count(s))pool.insert(g.canonical());
            }
        }
        assert(pool.size()==totals[j]);
        prev.assign(pool.begin(),pool.end());
    }
    cout<<"bases "<<prev.size()<<endl;
    set<U> out;
    for(U id:prev)extend(id,out);
    cout<<"candidates "<<out.size()<<endl;
    for(U id:out)cout<<id<<"\n";
}
