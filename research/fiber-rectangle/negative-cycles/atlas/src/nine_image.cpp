// Independent generation of every pair in (T.8) through n=13.
// Compiles with C++17 and takes no input. Never identifies two classes by a hash.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Assertions must be enabled.
#endif
namespace {
using namespace std;
using U=uint64_t;
constexpr int N=13;
using Row=array<int,N>;
int n;
struct G {
    Row adj{},d{};
    void put(int i,int j,int neg){
        assert(i!=j&&(neg==0||neg==1));
        adj[i]|=neg<<j;
        adj[j]|=neg<<i;
    }
    int neg(int i,int j) const{return adj[i]>>j&1;}
    int tri(int i,int j,int k) const {return neg(i,j)^neg(i,k)^neg(j,k);}
    int count(int i,int j)const{
        int r=__builtin_popcount(unsigned(adj[i]^adj[j]));
        return neg(i,j)?n-r:r;
    }
    int cube=0,vs=0;
    U fingerprint=0;
    G(int s,int e,int beta){
        for(int j=1;j<n;j++)for(int i=0;i<j;i++){
            int v=0;
            if(j<4)v=s>>((i^j)-1)&1;
            else if(j<8){
                if(i<4)v=((i>>(j>=6))^j)&1;
                else v=s>>(i>=6?4:j<6?3:5)&1;
            }
            else if(j==8)v=i<4?(i^(i>>1))&1:(i^(i<6&&beta))&1;
            else if(j>9){
                // w=9 has all positive incident edges. At each further exterior
                // vertex there are four signs for the colours and one for
                // each earlier exterior vertex other than w itself.
                if(i!=9){
                    int first=(j-10)*(j-3)/2;
                    v=e>>(first+(i<4?0:i<6?1:i<8?2:i==8?3:i-6))&1;
                }
            }
            put(i,j,v);
        }
        for(int i=0;i<n;i++){
            int d1=0,d2=0;
            for(int j=0;j<n;j++)if(j!=i){
                int u=count(i,j);
                d1+=u;
                d2+=u*u;
                if(j>i)cube+=u*u*u;
            }
            assert(d1%2==0);
            int u=d1/2;
            vs+=u*u*u;
            d[i]=d1*2000+d2;
            U v=d[i]+337;
            v*=0xa704ee9eb5bb4821ULL;
            v^=v>>29;
            fingerprint+=v*v;
        }
    }
    bool iso(const G& b) const{
        Row source{},dest{};
        for(int i=0;i<n;i++)source[i]=dest[i]=i;
        sort(source.begin(),source.begin()+n,[&](int x,int y){return d[x]<d[y];});
        sort(dest.begin(),dest.begin()+n,[&](int x,int y){return b.d[x]<b.d[y];});
        for(int i=0;i<n;i++)if(d[source[i]]!=b.d[dest[i]])return false;
        auto visit=[&](auto&& self,int level)->bool{
            if(level==n)return true;
            int v=source[level];
            for(int j=level;j<n&&d[v]==b.d[dest[j]];j++){
                int i=0;
                while(i<level&&count(v,source[i])==b.count(dest[j],dest[i])
                      &&(!i||tri(v,source[i],source[0])==b.tri(dest[j],dest[i],dest[0])))++i;
                if(i<level)continue;
                swap(dest[j],dest[level]);
                if(self(self,level+1))return true;
                swap(dest[j],dest[level]);
            }
            return false;
        };
        return visit(visit,0);
    }
};
struct Catalogue {
    map<U,vector<int>> bucket;
    vector<G> list;
    int id(const G& g){
        auto& hit=bucket[g.fingerprint];
        for(int i:hit)if(g.iso(list[i]))return i;
        int k=int(list.size());
        list.push_back(g);
        hit.push_back(k);
        return k;
    }
};
void run(){
    Catalogue c;
    map<pair<int,int>,int> ordered;
    int t=n-9,lim=1<<((t-1)*(t+6)/2);
    int inputs=0,same=0,tied=0;
    set<int> fixed;
    for(int s=0;s<64;s++)for(int e=0;e<lim;e++){
        G a(s,e,0),b(s,e,1);
        int h=0;
        for(int w=9;w<n;w++)h+=1-2*(a.neg(8,w)^a.neg(0,w));
        assert(a.cube-b.cube==-24*h&&a.vs-b.vs==-24*h);
        int x=c.id(a),y=c.id(b);
        ++inputs;
        if(!h)++tied;
        if(x==y){
            ++same;
            fixed.insert(x);
            assert(!h);
            continue;
        }
        if(x>y)swap(x,y);
        auto z=ordered.emplace(make_pair(x,y),abs(h));
        assert(z.first->second==abs(h));
    }
    map<int,int> deg,hist,values;
    for(auto &r:ordered){
        auto [x,y]=r.first;
        ++deg[x];++deg[y];++values[r.second];
    }
    int overlap=0;
    for(auto [x,y]:deg){
        hist[y]++;
        if(fixed.count(x))overlap++;
    }
    assert(deg.size()+fixed.size()-overlap==c.list.size());
    cout<<"n "<<n<<" configurations "<<inputs<<" H-zero "<<tied<<" same "<<same
        <<" classes "<<deg.size()<<" pairs "<<ordered.size()<<" fixed "<<fixed.size()
        <<" overlap "<<overlap<<endl;
    cout<<"  abs-H";
    for(auto [h,r]:values)cout<<" "<<h<<","<<r;
    cout<<" degrees";
    for(auto [h,r]:hist)cout<<" "<<h<<","<<r;
    cout<<endl;
}
}
int main(){for(n=10;n<=13;n++)run();}
