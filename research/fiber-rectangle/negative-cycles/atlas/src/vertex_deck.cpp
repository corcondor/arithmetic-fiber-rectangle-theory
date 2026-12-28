// Root at the largest vertex. Record every cycle's vertex set.
// g++ -O3 -std=c++17 -fopenmp vertex_deck.cpp -o vertex_deck
// ./vertex_deck results/local_vertex.txt 2
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <utility>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using Key=array<int,14>;
using Deck=array<Key,13>;
struct Code {uint64_t lo; int hi;};
struct Request {int n,w,pos;Code a,b;};
struct Profile{
    int n;
    int bit[13][13]{};
    Deck hits{};
    Key sums{};
    Profile(int n,Code code):n(n){
        int seq=0;
        for(int j=2;j<n;j++)for(int i=1;i<j;i++){
            bit[i][j]=bit[j][i]=(j==12?(code.hi>>i):(code.lo>>(seq++)))&1;
        }
        assert(code.hi>=0&&code.hi<4096&&code.hi%2==0);
        assert((code.lo>>seq)==0);
        int fac[13]={1};for(int i=1;i<13;i++)fac[i]=fac[i-1]*i;
        alignas(64) int partial[4096][12];
        for(int r=2;r<n;r++){
            int neg[12][12];
            for(int i=0;i<r;i++)for(int j=0;j<r;j++)
                neg[i][j]=bit[i][r]^bit[i][j]^bit[j][r];
            for(int mask=1;mask<1<<r;mask++){
                int L=__builtin_popcount(mask)+1;
                if(L==2){partial[mask][__builtin_ctz(mask)]=0;continue;}
                int temp=0;
                for(int ends=mask;ends;ends&=ends-1){
                    int u=__builtin_ctz(ends),sub=mask^(1<<u),path=0;
                    for(int prem=sub;prem;prem&=prem-1){
                        int v=__builtin_ctz(prem),x=partial[sub][v];
                        path+=neg[u][v]?fac[L-3]-x:x;
                    }
                    partial[mask][u]=path;temp+=path;
                }
                assert(temp%2==0);
                int add=temp/2;
                sums[L]+=add;
                hits[r][L]+=add;
                for(int u=mask;u;u&=u-1)hits[__builtin_ctz(u)][L]+=add;
            }
        }
        for(int L=3;L<=n;L++){
            int64_t check=0;
            for(int i=0;i<n;i++)check+=hits[i][L];
            assert(check==int64_t(L)*sums[L]);
        }
        sort(hits.begin(),hits.begin()+n);
    }
};
int main(int argc,char**argv){
    assert(argc==3);
    int th=stoi(argv[2]);assert(th>=1&&th<=32);
    ifstream f(argv[1]);assert(f);
    vector<Request> row;
    string line;
    while(getline(f,line)){
        if(line.empty())continue;
        istringstream in(line);
        Request r{};
        int t;
        char x,y;
        in>>r.n>>t>>r.w>>r.pos>>r.a.lo>>x>>r.a.hi>>r.b.lo>>y>>r.b.hi;
        assert(in&&x==','&&y==','&&t==13&&(r.n>=11&&r.n<=13));
        string z; assert(!(in>>z));
        row.push_back(r);
    }
    assert(f.eof()&&!row.empty());
    vector<int> first(row.size());
    #pragma omp parallel for num_threads(th) schedule(dynamic,32)
    for(int u=0;u<int(row.size());u++){
        const auto&r=row[u];
        int n=r.n;
        Profile a(n,r.a),b(n,r.b);
        assert(a.sums==b.sums);
        assert(r.w==(n==11||a.sums[3]*12==n*(n-1)*(n-2)?1:2));
        int j=n+1;
        for(int i=0;i<n;i++)
            for(int L=3;L<j;L++)if(a.hits[i][L]!=b.hits[i][L])j=L;
        assert(j>=6&&j!=n);
        first[u]=j;
    }
    for(int n:{11,12,13}){
        int m=0;
        map<int,int> count,example;
        for(size_t u=0;u<row.size();u++)if(row[u].n==n){
            m++;count[first[u]]+=row[u].w;
            example.emplace(first[u],row[u].pos);
        }
        cout<<"n "<<n<<" stored pairs "<<m<<endl;
        for(auto [cut,t]:count)cout<<"first "<<cut<<" weighted pairs "<<t<<" example row "<<example.at(cut)<<endl;
    }
    cout<<"PASS"<<endl;
}
