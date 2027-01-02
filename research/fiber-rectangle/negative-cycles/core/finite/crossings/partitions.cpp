// Certificate of spanning over Z for two-tree partitions.
// Standard input: plantri -bc4a n (6 <= n <= 26, primal order 2n-4).
// Example: g++ -std=c++17 -O3 partitions.cpp -o partitions
//          plantri -bc4a 14 | ./partitions 14
// Compile with assertions. No floating point and no probabilistic step.
#ifdef NDEBUG
#error "assertions are part of the certificate"
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using B=uint32_t;
constexpr int V=26;
inline B bit(int j){return B(1)<<j;}
inline int countbits(B x){return __builtin_popcount(x);}
struct Scan {
    int n=0,omit=-1;
    B e[V]{},prev[V]{};
    int ord[V]{},w[V]{};
    int pivot[V]{},row[V][V]{},r=0;
    B base=0;
    long long total=0;
    vector<B> save;
    bool early=false,keep=false;
    void parse(const string& line,int expected){
        istringstream is(line);
        string rep; is>>n>>rep;
        assert(n==expected && n>=6 && n<=V);
        int i=0;
        for(char a:rep){
            if(a==','){++i;continue;}
            int j=a-'a';
            assert(i<n && j>=0 && j<n && i!=j && !(e[i]&bit(j)));
            e[i]|=bit(j);
        }
        assert(i+1==n);
        int deg=0;
        for(i=0;i<n;++i){
            int d=countbits(e[i]);
            assert(d>=4 && d%2==0);
            deg+=d;
            if(omit<0 && d==4)omit=i;
            for(int j=0;j<n;++j)if(e[i]&bit(j)){
                assert(e[j]&bit(i));
                // In a 4-connected triangulation these are exactly
                // the two triangular faces at the edge.
                assert(countbits(e[i]&e[j])==2);
            }
        }
        assert(deg==6*n-12 && omit>=0);
        B seen=0;
        for(i=0;i<n;++i){
            int score=-1,u=-1;
            for(int j=0;j<n;++j)if(!(seen&bit(j))){
                int s=64*countbits(seen&e[j])+countbits(e[j]);
                if(s>score){score=s; u=j;}
            }
            ord[i]=u;
            w[i]=countbits(e[u])/2-1;
            for(int j=0;j<i;j++)if(e[u]&bit(ord[j]))prev[i]|=bit(j);
            seen|=bit(u);
        }
    }
    // Project a difference by deleting a coordinate of weight one.
    // Each accepted pivot proves an additional generator over Z.
    // To keep products in range, discard any row exceeding 10^6.
    void offer(B x){
        if(r==n-1)return;
        int a[V];
        for(int j=0;j<n;++j){
            a[j]=int((x>>j)&1)-int((base>>j)&1);
            if(ord[j]==omit)a[j]=0;
        }
        for(int i=0;i<r;++i){
            int t=a[pivot[i]];
            if(!t)continue;
            for(int j=0;j<n;++j){
                int64_t y=a[j]-int64_t(t)*row[i][j];
                if(y>1000000 || y< -1000000)return;
                a[j]=int(y);
            }
        }
        for(int j=0;j<n;++j)if(abs(a[j])==1){
            pivot[r]=j;
            for(int k=0;k<n;++k)row[r][k]=a[j]*a[k];
            ++r;
            return;
        }
    }
    void accept(B s){
        int a=0;
        for(int j=0;j<n;++j)if(s&bit(j))a+=w[j];
        assert(a==n-3);
        if(total==0)base=s;
        ++total;
        if(keep || r<n-1)save.push_back(s);
        if(r<n-1){
            offer(s); offer(s^(bit(n)-1));
        }
    }
    // Components of the two induced forests. Reject a color as soon
    // as the new vertex touches the same component at two vertices.
    void dfs(int k,B black,const B* comp,int z){
        if(early && r==n-1)return;
        if(k==n){assert(z==2);accept(black);return;}
        B child[V];
        for(int c=0;c<=(k!=0);++c){
            B near=prev[k]&(c?black:((bit(k)-1)^black)),join=bit(k);
            bool ok=true; int t=0;
            for(int i=0;i<z;++i){
                B x=near&comp[i];
                if(!x)child[t++]=comp[i];
                else if(x&(x-1)){ok=false;break;}
                else join|=comp[i];
            }
            if(!ok)continue;
            child[t++]=join;
            dfs(k+1,c?black|bit(k):black,child,t);
        }
    }
    bool solve(){
        dfs(0,0,nullptr,0);
        // Earlier unused rows can have a unit pivot after new rows.
        int last;
        do {
            last=r;
            if(r<n-1)for(B s:save){offer(s);offer(s^(bit(n)-1));}
        }while(last<r);
        return r==n-1;
    }
};
#ifndef EDGE_TEST
int main(int argc,char** argv){
    assert(argc==2 || argc==3);
    const int n=stoi(argv[1]);
    const bool early=argc==3 && string(argv[2])=="early";
    assert(early || argc==2);
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int64_t graphs=0,partitions=0,missing=0;
    string line;
    while(getline(cin,line))if(!line.empty()){
        Scan a;a.early=early;a.parse(line,n);
        if(!a.solve()){
            if(++missing<=3)cerr<<"Uncertified "<<line<<" rank "<<a.r<<endl;
        }
        ++graphs;partitions+=a.total;
    }
    assert(cin.eof());
    assert(graphs>0 || n==7 || n==9);
    cout<<"dual "<<n<<" primal "<<2*n-4<<" graphs "<<graphs
        <<(early?" visited ":" tours ")<<partitions<<" missing "<<missing<<"\n";
    return missing?1:0;
}
#endif
