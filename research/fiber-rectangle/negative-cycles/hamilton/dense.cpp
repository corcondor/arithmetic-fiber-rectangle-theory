// Enumerate simple circles once by minimum starting vertex and orientation.
// Compile: g++ -O3 -std=c++17 dense.cpp -o dense
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr int maxn=11;
U edge(int u, int v){
    if(u<v)swap(u,v);
    return U(1)<<(u*(u-1)/2+v);
}
struct space{
    U rows[64]{},ref=0;
    int dim=0;
    long long count=0;
    void add(U m){
        if(!count)ref=m;
        count++;m^=ref;
        while(m){int bit=__builtin_ctzll(m);
            if(!rows[bit]){rows[bit]=m;dim++;break;}m^=rows[bit];
        }
    }
};

int sizes[12]{};
long long seen=0;
void check(int n,const vector<pair<int,int>>& components) {
    // The complement has maximum degree at most two.
    U miss=0; int v=0;
    for(auto [k,c]:components){
        for(int j=1;j<k;j++)miss|=edge(v+j-1,v+j);
        if(c)miss|=edge(v,v+k-1);
        v+=k;
    }
    assert(v==n);
    int e=n*(n-1)/2-__builtin_popcountll(miss);
    space C[maxn+1];
    auto dfs=[&](auto&& go,int u,int first,int v,int mask,int k,U p)->void{
        if(k>=3 && v>first && !(miss&edge(u,v)))C[k].add(p^edge(u,v));
        for(int w=u+1;w<n;w++)if(!(mask&(1<<w)) && !(miss&edge(v,w)))
            go(go,u,first,w,mask|(1<<w),k+1,p^edge(v,w));
    };
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(!(miss&edge(i,j)))
        dfs(dfs,i,j,j,(1<<i)|(1<<j),2,edge(i,j));
    for(int j=3;j<=n;j++){
        if(!C[j].count || C[j].dim!=e-n){
            cerr<<"Mismatch at n="<<n<<" length "<<j<<"\n";
            exit(2);
        }
        ++seen;
    }
    ++sizes[n];
}
int main(){
    vector<pair<int,int>> p;
    for(int n=4;n<=11;n++){
        int d=n-1-(3*n)/4;
        assert(d<=2);
        auto enumerate=[&](auto&& rec,int remain,int previous)->void{
            if(!remain){check(n,p);return;}
            for(int k=1;k<=remain;k++){
                if(k>=2 && d==0)break;
                if(k>=3 && d<=1)break;
                for(int c=0;c<=int(k>=3);c++){
                    if(2*k+c<previous)continue;
                    p.push_back({k,c});rec(rec,remain-k,2*k+c);p.pop_back();
                }
            }
        };
        enumerate(enumerate,n,2);
        cout<<"n="<<n<<" hosts="<<sizes[n]<<" cumulative length tests="<<seen<<endl;
    }
    cout<<"PASS\n";
}
