// Independent all-support check for the q=32, K65 example.
// U indexes subsets of G\{0}; bit i means label i. No canonical table is used.
// Traverse the GL(5,2) orbits using the 5-cycle, transposition and transvection.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint32_t;
constexpr U f=0x33acff94u,g=0x655bcbbau;
unsigned C[32][11]{},image[3][4][256]{};
int label(int z,int op){
    if(!op)return (z>>1)|((z&1)<<4);
    if(op==1)return (z&28)|((z&1)<<1)|((z&2)>>1);
    return z^((z&1)<<1);
}
void init(){
    for(int j=0;j<32;j++){
        C[j][0]=1;
        if(j)for(int k=1;k<=10;k++)C[j][k]=C[j-1][k]+C[j-1][k-1];
    }
    for(int op=0;op<3;op++)for(int b=0;b<4;b++)for(int t=1;t<256;t++){
        int i=__builtin_ctz(t);
        image[op][b][t]=image[op][b][t&(t-1)]|(U(1)<<label(8*b+i,op));
    }
}
unsigned index_set(U x){
    unsigned ans=0;
    for(int j=1;x;x&=x-1,j++){
        int i=__builtin_ctz(x);assert(i>0);
        ans+=C[i-1][j];
    }
    return ans;
}
int k;
vector<bool> seen;
vector<U> level;
uint64_t all,cnt;
void orbit(U seed){
    auto p=index_set(seed);
    if(seen[p])return;
    seen[p]=true;
    level.clear();level.push_back(seed);
    int delta=0;
    for(unsigned l=0;l<level.size();l++){
        U z=level[l];
        delta+=__builtin_parity(z&f)-__builtin_parity(z&g);
        for(int op=0;op<3;op++){
            U y=0;
            for(int b=0;b<4;b++)y|=image[op][b][(z>>(b*8))&255];
            auto j=index_set(y);
            if(!seen[j]){seen[j]=true;level.push_back(y);}
        }
    }
    all+=level.size();
    cout<<k<<" "<<seed<<" "<<level.size()<<" "<<delta<<"\n";
}
void choose(int a,int need,U mask,int sum){
    if(need==1){
        if(sum>=a){cnt++;orbit(mask|(U(1)<<sum));}
        return;
    }
    for(int i=a;i<=32-need;i++)choose(i+1,need-1,mask|(U(1)<<i),sum^i);
}
int main(){
    init();
    for(k=3;k<=10;k++){
        seen.assign(C[31][k],false);cnt=all=0;
        choose(1,k,0,0);
        assert(cnt==all);
        cerr<<"size "<<k<<" subsets "<<all<<"\n";
    }
}
