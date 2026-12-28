// Signed subset DP directly on K_{2q+1} for all q=4,8 completions.
// Compare the resulting table with rectangles.py.
#include <array>
#include <vector>
#include <cstdint>
#include <iostream>
#include <cassert>
using namespace std;
using I=int64_t;
using V=array<I,16>;
V signed_cycles(int q,int word){
    int n=2*q+1;
    int a[17][17];
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int t=0;
        if(i<q&&j>=q){
            int u=(j-q)%q;
            t=(__builtin_popcount(unsigned(i&u))^(word>>u))&1;
        }
        a[i][j]=a[j][i]=1-2*t;
    }
    V c{};
    vector<array<I,16>> dp(1<<(n-1));
    for(int root=0;root<n-2;root++){
        for(int m=1;m<(1<<(n-root-1));m++){
            int k=1+__builtin_popcount(unsigned(m));
            if(k>15)continue;
            for(int r=m;r;r&=r-1){
                int j=__builtin_ctz(unsigned(r)),v=root+1+j;
                int z=m^(1<<j); I x=0;
                if(!z)x=a[root][v];
                for(int b=z;b;b&=b-1){
                    int i=__builtin_ctz(unsigned(b));
                    x+=dp[z][i]*a[root+1+i][v];
                }
                dp[m][j]=x;
                if(k>=3)c[k]+=x*a[root][v];
            }
        }
    }
    for(I& x:c){assert(x%2==0);x/=2;}
    return c;
}
int main(){
    for(int q:{4,8}){
        auto base=signed_cycles(q,0);
        for(int f=0;f<(1<<q);f+=2){
            auto v=signed_cycles(q,f);
            cout<<q<<" "<<f;
            for(int j=3;j<=min(15,2*q+1);j++){
                assert((base[j]-v[j])%2==0);
                cout<<" "<<(base[j]-v[j])/2;
            }
            cout<<"\n";
        }
    }
}
