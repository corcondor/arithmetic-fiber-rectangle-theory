// Distances and the nine-vertex construction. No sampling and no floating-point decisions.
// Run from a directory next to results: ./proximity ../results [n first] [n last]
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Keep the consistency checks enabled.
#endif
namespace {
constexpr int N=13;
int n,full;
using U=uint64_t;
using Word=array<int,N>;
int size_of(int a){return __builtin_popcount(unsigned(a));}
int bit(int a){return __builtin_ctz(unsigned(a));}
struct Edge {int i,j;int mask()const{return (1<<i)|(1<<j);}};
vector<Edge> edges;
struct Graph{
    Word adj{};
    int neg(int i,int j)const{return (adj[i]>>j)&1;}
    int tri(int i,int j,int k)const{return neg(i,j)^neg(i,k)^neg(j,k);}
    int row(int i,int j)const{
        return (adj[i]^adj[j]^(neg(i,j)?full:0))&~((1<<i)|(1<<j));
    }
    void change(Edge e){adj[e.i]^=1<<e.j;adj[e.j]^=1<<e.i;}
    Graph(U g,int top=0){
        int p=0;
        for(int j=2;j<min(12,n);j++)for(int i=1;i<j;i++){
            if(g>>p&1)change({i,j});
            ++p;
        }
        assert(!(g>>p));
        if(n==13)for(int i=1;i<12;i++)if(top>>i&1)change({i,12});
    }
};
// Per-vertex multiset of negative triangle counts at its incident edges.
// A four-bit digit is sufficient even when the full degree is twelve.
struct Invariant {
    array<U,N> key{};
    array<U,N> sorted;
    int triangles=0;
    explicit Invariant(const Graph& a,int omit=-1){
        int mask=omit<0?full:full^(1<<omit);
        for(auto e:edges)if(e.i!=omit&&e.j!=omit){
            int t=size_of(a.row(e.i,e.j)&mask);
            triangles+=t;
            U h=U(1)<<(4*t);key[e.i]+=h;key[e.j]+=h;
        }
        assert(triangles%3==0);triangles/=3;
        sorted=key;sort(sorted.begin(),sorted.end());
    }
};
// Return the least number of changed edges incident to the omitted vertex.
// Without an omitted vertex, this is an exact test for switching isomorphism.
int match(const Graph& a,const Invariant& ai,const Graph& b,const Invariant& bi,int x=-1,int y=-1){
    if(ai.sorted!=bi.sorted)return N;
    Word dom{},order{},perm{};
    int m=0;
    for(int i=0;i<n;i++)if(i!=x){
        order[m++]=i;
        for(int j=0;j<n;j++)if(j!=y&&ai.key[i]==bi.key[j])dom[i]|=1<<j;
        if(!dom[i])return N;
    }
    sort(order.begin(),order.begin()+m,[&](int i,int j){return size_of(dom[i])<size_of(dom[j]);});
    int best=N;
    auto search=[&](auto&& self,int d,int free,int z)->void{
        if(min(z,d-z)>=best)return;
        if(d==m){best=min(z,m-z);return;}
        int i=order[d];
        for(int mask=free&dom[i];mask;mask&=mask-1){
            int j=bit(mask),q=1;
            while(q<d&&a.tri(order[0],order[q],i)==b.tri(perm[0],perm[q],j))q++;
            if(q<d)continue;
            perm[d]=j;
            int u=z;
            if(d&&x>=0)u+=a.tri(x,order[0],i)^b.tri(y,perm[0],j);
            self(self,d+1,free^(1<<j),u);
            if(!best)return;
        }
    };
    search(search,0,y<0?full:full^(1<<y),0);
    return best;
}
struct Item {
    Graph g;
    Invariant inv;
    vector<Invariant> cards;
    explicit Item(Graph a):g(a),inv(a){
        for(int v=0;v<n;v++)cards.emplace_back(a,v);
    }
};
int star(const Item& a,const Item& b){
    int d=N;
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        if(a.cards[i].triangles!=b.cards[j].triangles)continue;
        d=min(d,match(a.g,a.cards[i],b.g,b.cards[j],i,j));
        if(d<=1)return d;
    }
    return d;
}
bool separate(const Item& a,const Item& b){
    int code[13][13]={};
    for(auto [i,j]:edges)code[i][j]=n-2-2*size_of(a.g.row(i,j));
    // Two disjoint changed edges never occur in the same triangle.
    // Triangles and vertex degrees therefore give exact initial filters.
    Word D{},T{};
    int dd[13][13][N]={};
    for(auto [i,j]:edges){
        D[i]+=size_of(a.g.row(i,j));
        D[j]+=size_of(a.g.row(i,j));
        T[i]+=size_of(b.g.row(i,j));
        T[j]+=size_of(b.g.row(i,j));
        for(int k=0;k<n;k++)dd[i][j][k]=k==i||k==j?code[i][j]:1-2*a.g.tri(i,j,k);
    }
    U dest=0;for(int k=0;k<n;k++){D[k]/=2;T[k]/=2;dest+=U(T[k])*T[k];}
    for(int l=0;l<int(edges.size());l++)for(int r=0;r<l;r++){
        auto [i,j]=edges[l];auto [u,v]=edges[r];
        if(code[i][j]+code[u][v]||i==u||i==v||j==u||j==v)continue;
        U s=0;
        for(int k=0;k<n;k++){
            int z=D[k]+dd[i][j][k]+dd[u][v][k];
            s+=U(z)*z;
        }
        if(s!=dest)continue;
        auto t=a.g;t.change(edges[l]);t.change(edges[r]);
        Invariant h(t);
        if(match(t,h,b.g,b.inv)==0)return true;
    }
    return false;
}
// A,B,C,d,W tests for (T.8).  Triangle signs do not depend on the representative.
bool nine(const Item& a,const Item& b){
    if(n<10)return false;
    struct Pair {int middle;Edge base;};
    Pair options[2*N*N];int r=0;
    for(auto e:edges){
        int x=a.g.row(e.i,e.j);
        if(size_of(x)==5)options[r++]={x,e};
        if(n-2-size_of(x)==5)options[r++]={full^x^e.mask(),e};
    }
    for(int p=0;p<r;p++)for(int q=0;q<p;q++){
        if(options[p].middle!=options[q].middle)continue;
        Edge B=options[p].base,C=options[q].base;
        if(B.mask()&C.mask())continue;
        int U=options[p].middle, W=full^B.mask()^C.mask()^U;
        assert(W&&size_of(W)==n-9);
        int w=bit(W);
        auto s=[&](int i,int j){return a.g.tri(w,i,j);};
        if(s(B.i,C.i)!=s(B.i,C.j)||s(B.i,C.i)!=s(B.j,C.i)||s(B.i,C.i)!=s(B.j,C.j))continue;
        for(int zz=U;zz;zz&=zz-1){
            int d=bit(zz),A=U^(1<<d);
            bool ok=true;
            int ids[4]={-1,-1,-1,-1},value=-1;
            for(int u=A;u;u&=u-1){
                int i=bit(u),x=s(i,B.i),y=s(i,C.i);
                if(s(i,B.j)==x||s(i,C.j)==y||ids[2*x+y]>=0){ok=false;break;}
                ids[2*x+y]=i;
                int c=x^y^s(d,i);
                if(value!=-1&&value!=c){ok=false;break;}
                value=c;
                for(int z=W^(1<<w);z;z&=z-1)
                    if(s(i,bit(z))!=s(bit(A),bit(z))){ok=false;break;}
                if(!ok)break;
            }
            if(!ok||s(d,B.i)==s(d,B.j)||s(d,C.i)==s(d,C.j))continue;
            for(int k=1;k<=3;k++){
                int j=k==1?2:1;
                if(s(ids[0],ids[k])!=s(ids[j],ids[j^k]))ok=false;
            }
            if(!ok)continue;
            auto t=a.g;t.change({B.i,d});t.change({B.j,d});
            if(match(t,Invariant(t),b.g,b.inv)==0)return true;
        }
    }
    return false;
}
void run(const string& root,int k){
    n=k;full=(1<<n)-1;edges.clear();
    for(int j=1;j<n;j++)for(int i=0;i<j;i++)edges.push_back({i,j});
    string file=root+"/collisions_"+to_string(n)+(n==12?"_0_110":n==13?"_0_143":"")+".txt";
    ifstream in(file);assert(in);
    long long groups=0,classes=0,pairs=0;
    // star distances 1..6; 7 means no common vertex-deletion switching class
    long long byclass[8]={},bypair[8]={},D[4]={},P[4]={};
    map<tuple<int,int,int>,long long> table;
    string line;
    while(getline(in,line)){
        if(line.empty())continue;
        istringstream stream(line);
        int m=0,b3=0;
        string t;
        stream>>m;
        assert(m>=2&&m<=6);
        if(n<13){stream>>t;assert(t=="NCV");}
        stream>>b3;
        for(int j=4;j<=n;j++)stream>>t;
        if(n<13){stream>>t;assert(t=="classes");}
        vector<Item> items;
        for(int i=0;i<m;i++){
            U g;int v=0;
            stream>>g;
            if(n==13){char sep;stream>>sep>>v;assert(sep==','&&v>=0&&v<4096&&v%2==0);}
            assert(stream);
            items.emplace_back(Graph(g,v));
            assert(items.back().inv.triangles==b3);
        }
        assert(!(stream>>t));
        int wt=n<12||2*b3==n*(n-1)*(n-2)/6?1:2;
        groups+=wt;classes+=m*wt;
        int best[6],shortest[6],gadget[6]={};
        fill(best,best+6,7);fill(shortest,shortest+6,3);
        for(int i=0;i<m;i++)for(int j=0;j<i;j++){
            const Item&a=items[i];const Item&b=items[j];
            int x=min(7,star(a,b));assert(x>0);
            bool f=separate(a,b),g=x<=2&&nine(a,b);
            int u=min(x,f?2:3);
            best[i]=min(best[i],x);best[j]=min(best[j],x);
            shortest[i]=min(shortest[i],u);shortest[j]=min(shortest[j],u);
            if(g)gadget[i]=gadget[j]=1;
            table[{x,f,g}]+=wt;
            bypair[x]+=wt;P[u]+=wt;P[0]+=g*wt;pairs+=wt;
        }
        for(int i=0;i<m;i++){byclass[best[i]]+=wt;D[shortest[i]]+=wt;D[0]+=wt*gadget[i];}
    }
    assert(in.eof()&&groups);
    cout<<"n "<<n<<" groups "<<groups<<" classes "<<classes<<" pairs "<<pairs<<endl;
    for(auto [k,v]:table){
        auto [s,z,g]=k;
        cout<<"  star "<<s<<" separate "<<z<<" gadget "<<g<<" pairs "<<v<<"\n";
    }
    auto show=[](const string& desc,const long long*y,const long long*x){
        cout<<desc<<" d-1 "<<y[1]<<" d-2 "<<y[2]<<" d-more "<<y[3]<<" gadget "<<y[0]<<" star";
        for(int i=1;i<=7;i++)cout<<" "<<x[i];
        cout<<endl;
    };
    show("classes",D,byclass);show("pairs",P,bypair);
    assert(D[1]+D[2]+D[3]==classes&&P[1]+P[2]+P[3]==pairs);
    if(n%2)assert(!D[1]);
}
}
int main(int argc,char**argv){
    string root=argc>1?argv[1]:"../results";
    int f=argc>2?atoi(argv[2]):8,t=argc>3?atoi(argv[3]):13;
    assert(8<=f&&f<=t&&t<=13);
    for(int n=f;n<=t;n++)run(root,n);
}
