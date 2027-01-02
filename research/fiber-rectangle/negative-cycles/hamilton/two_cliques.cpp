// Enumerate simple circles once by minimum starting vertex and orientation.
// Compile: g++ -O3 -std=c++17 two_cliques.cpp -o two_cliques
#include <algorithm>
#include <array>
#include <cassert>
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

#include <cstdlib>
#include <numeric>
// First a vertices form one clique, next b the other. H is a bit mask
// for the a*b pairs between them. Duplicate row and column orders are OK.
int main(){
    for(auto [a,b]:vector<pair<int,int>>{{3,3},{3,4},{3,5},{3,6},{4,4},{4,5}}){
        int n=a+b;
        long long tested=0,hamHosts=0,allLengths=0,matching3=0;
        long long by4=0,hn=0,by3=0;
        // For larger orders, one representative per sorted sequence of rows.
        // This covers all choices, as vertex permutations within cliques preserve every test.
        for(int h=0;h<(1<<(a*b));++h){
            auto row=[&](int j){return (h>>(a*j))&((1<<a)-1);};
            bool sorted=true;
            for(int j=1;j<b;j++)if(row(j)<row(j-1))sorted=false;
            if(!sorted)continue;
            int d[11]{},reach=0;
            U mask=0;
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)
                if(i<a||j>=a||(row(i-a)>>j&1)){
                    mask|=edge(i,j);
                    if(i>=a&&j<a){d[i]|=1<<j;d[j]|=1<<i;}
                }
            int parts=0;
            for(int i=0;i<n;i++)if(d[i]&&!(reach>>i&1)){
                parts++;reach|=1<<i;
                for(int pass=0;pass<n;pass++)for(int j=0;j<n;j++)
                    if(reach>>j&1)reach|=d[j];
            }
            int nu=0;
            auto match=[&](auto&& f,int i,int used)->void{
                if(i==a){nu=max(nu,__builtin_popcount(unsigned(used)));return;}
                f(f,i+1,used);
                for(int v=d[i]&~used;v;v&=v-1)f(f,i+1,used|(v&-v));
            };match(match,0,0);
            int r=__builtin_popcountll(mask)-n+1+(h==0);
            int e=__builtin_popcount(unsigned(h));
            space C[maxn+1];
            auto go=[&](auto&& f,int u,int first,int v,int used,int k,U p)->void{
                if(k>=3&&v>first&&(mask&edge(u,v)))C[k].add(p^edge(u,v));
                for(int w=u+1;w<n;w++)if(!(used>>w&1)&&(mask&edge(v,w)))
                    f(f,u,first,w,used|(1<<w),k+1,p^edge(v,w));
            };
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(mask&edge(i,j))
                go(go,i,j,j,(1<<i)|(1<<j),2,edge(i,j));
            bool yes=true;
            for(int l=3;l<=n;l++)if(C[l].count){
                int q=r-C[l].dim;
                if(q!=1)yes=false;
                if(nu>=3){
                    int pred=(l==3?parts:(e==3&&(l==n||(l==4&&n==6))?2:1));
                    if(q!=pred){cerr<<"span mismatch "<<a<<" "<<b<<" H "<<h<<" l "<<l<<" obs "<<q<<" pred "<<pred<<endl;return 1;}
                }
            }
            bool expected=(nu>=3&&parts==1)||(a==3&&b==3&&e<=1);
            bool hamGood=nu>=3&&e>=4;
            if(yes!=expected||bool(C[n].count)!=(nu>=2)||(nu>=2&&(C[n].dim==r-1)!=hamGood)){
                cerr<<"host mismatch a,b="<<a<<","<<b<<" mask="<<h<<endl;return 1;
            }
            tested++;
            if(nu>=2)hamHosts++;
            if(nu>=3)matching3++;
            if(yes)allLengths++;
            if(C[n].count&&C[n].dim==r-1)hn++;
            if(C[4].count&&C[4].dim==r-1)by4++;
            if(C[3].count&&C[3].dim==r-1)by3++;
        }
        cout<<a<<"+"<<b<<" row-sorted="<<tested<<" Hamiltonian="<<hamHosts
            <<" matching>=3="<<matching3<<" good3="<<by3<<" good4="<<by4
            <<" goodH="<<hn<<" goodAll="<<allLengths<<endl;
    }
    cout<<"PASS\n";
}
