// Independent audit of every nonsingleton vector stored by twelve/census13.
// No census headers, fingerprints, signed sums or root catalogs are used.
// g++ -O3 -std=c++17 -fopenmp audit_collisions.cpp -o audit_collisions
// audit_collisions 13 collisions_13_0_143.txt 4
#include <cstdio>
#include <iostream>
#include <cassert>
#include <array>
#include <vector>
#include <map>
#include <set>
#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <cstdint>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using namespace std;
namespace {
using Vec = array<int,14>;
struct Input {
    uint64_t first;
    int last;
};
struct Group {
    Vec values{};
    vector<Input> examples;
};
struct Signed {
    int n;
    int E[13][13]{}, d[13]{};
    array<int,13> neighborhood[13]{};
    explicit Signed(int n,Input q) : n(n) {
        int k=0;
        for(int j=2;j<min(12,n);++j)
            for(int i=1;i<j;++i)E[i][j]=E[j][i]=int((q.first>>(k++))&1);
        assert((q.first>>k)==0);
        if(n==13){
            assert(q.last>=0 && q.last<4096 && q.last%2==0);
            for(int i=1;i<=11;++i)E[i][12]=E[12][i]=(q.last>>i)&1;
        }
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
            if(neg(i,j,k)){
                d[i]++;d[j]++;d[k]++;
                neighborhood[i][j]++;neighborhood[i][k]++;
                neighborhood[j][i]++;neighborhood[j][k]++;
                neighborhood[k][i]++;neighborhood[k][j]++;
            }
        for(int i=0;i<n;i++)sort(neighborhood[i].begin(),neighborhood[i].end());
    }
    int neg(int i,int j,int k) const {return E[i][j]^E[j][k]^E[k][i];}
    bool same(const Signed& h) const {
        // Match vertices by the whole multiset of incident pair counts,
        // then explicitly compare every triangular face.
        array<int,13> perm{},order{},domains{};
        for(int i=0;i<n;++i){
            for(int j=0;j<n;++j)if(neighborhood[i]==h.neighborhood[j])domains[i]|=1<<j;
            if(!domains[i])return false;
            order[i]=i;
        }
        sort(order.begin(),order.begin()+n,[&](int i,int j){
            return __builtin_popcount(domains[i])<__builtin_popcount(domains[j]);
        });
        auto extend=[&](auto&& self,int t,int avail)->bool{
            if(t==n)return true;
            int x=order[t];
            for(int m=domains[x]&avail;m;m&=m-1){
                int y=__builtin_ctz(m);perm[x]=y;
                bool possible=true;
                for(int i=0;i<t&&possible;i++)for(int j=0;j<i;j++){
                    int a=order[i],b=order[j];
                    if(neg(x,a,b)!=h.neg(y,perm[a],perm[b])){possible=false;break;}
                }
                if(possible&&self(self,t+1,avail^(1<<y)))return true;
            }
            return false;
        };
        return extend(extend,0,(1<<n)-1);
    }
    Vec counts() const {
        Vec sums{};
        // At each largest vertex r, switch to make all edges incident
        // to it positive. A negative cycle becomes a negative path on
        // the remaining vertices in two orientations.
        int fac[13]={1};
        for(int i=1;i<=12;i++)fac[i]=i*fac[i-1];
        alignas(64) int paths[4096][12];
        for(int r=2;r<n;r++){
            int sign[12][12];
            for(int i=0;i<r;i++)for(int j=0;j<r;j++)sign[i][j]=neg(i,r,j);
            for(int s=1;s<(1<<r);s++){
                int size=__builtin_popcount(s);
                if(size==1){paths[s][__builtin_ctz(s)]=0;continue;}
                int total=fac[size-2],temp=0;
                for(int choices=s;choices;choices&=choices-1){
                    int v=__builtin_ctz(choices);
                    int t=s^(1<<v),howmany=0;
                    for(int m=t;m;m&=m-1){
                        int w=__builtin_ctz(m),x=paths[t][w];
                        howmany+=sign[v][w]?total-x:x;
                    }
                    paths[s][v]=howmany;
                    temp+=howmany;
                }
                assert(temp%2==0);
                sums[size+1]+=temp/2;
            }
        }
        return sums;
    }
};
}
int main(int argc,char** argv){
    if(argc!=4){cerr<<"usage: audit_collisions 12|13 FILE THREADS\n";return 2;}
    int n=stoi(argv[1]),threads=stoi(argv[3]);
    assert((n==12||n==13)&&threads>0);
    ifstream in(argv[2]);assert(in);
    string line;
    vector<Group> data;
    set<Vec> seen;
    int records=0,classes=0;
    map<int,int> sizes;
    while(getline(in,line)){
        if(line.empty())continue;
        istringstream s(line);
        int m=0;s>>m;assert(s&&m>=2);
        Group g;
        string z;
        if(n==12){s>>z;assert(z=="NCV");}
        for(int j=3;j<=n;j++)s>>g.values[j];
        if(n==12){s>>z;assert(z=="classes");}
        int h=g.values[3];
        assert(h>=0&&h<=n*(n-1)*(n-2)/12);
        int weight=(h==n*(n-1)*(n-2)/12)?1:2;
        for(int i=0;i<m;i++){
            Input q{};s>>q.first;
            if(n==13){char sep;s>>sep>>q.last;assert(sep==',');}
            assert(s);
            g.examples.push_back(q);
        }
        assert(!(s>>z));
        assert(seen.insert(g.values).second);
        data.push_back(move(g));records+=m;classes+=weight*m;sizes[m]+=weight;
    }
    assert(!data.empty()&&in.eof());
    cout<<"n "<<n<<" groups "<<data.size()<<" representatives "<<records<<endl;
    #pragma omp parallel for num_threads(threads) schedule(dynamic,64)
    for(int j=0;j<(int)data.size();j++){
        auto& g=data[j];
        vector<Signed> row;
        for(auto q:g.examples){
            Signed graph(n,q);
            assert(graph.counts()==g.values);
            for(auto& h:row)assert(!graph.same(h));
            row.push_back(graph);
        }
    }
    int deficit=0;
    for(auto [m,a]:sizes)deficit+=(m-1)*a;
    cout<<"weighted";
    for(auto [m,a]:sizes)cout<<" "<<m<<":"<<a;
    cout<<" colliding classes "<<classes<<" deficit "<<deficit<<endl;
    cout<<"All lengths, all representatives, all within-group pairs checked."<<endl;
}
