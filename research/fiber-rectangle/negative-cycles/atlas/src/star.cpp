// Integer DP for signed simple paths with both endpoints in the
// 2q-vertex base. Extending the path by the new vertex makes one cycle.
#include <array>
#include <cstdint>
#include <iostream>
#include <cassert>
#include <vector>
using namespace std;
using I=int64_t;
using P=array<I,16>;
int main(){
    for(int q:{4,8}){
        int n=2*q, a[16][16]={};
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            int bit=i<q&&j>=q&&__builtin_parity((unsigned)(i&(j-q)));
            a[i][j]=a[j][i]=1-2*bit;
        }
        vector<vector<P>> tot(n,vector<P>(n));
        for(int start=0;start<n;start++){
            vector<P> dp(1<<n);
            for(int m=0;m<(1<<n);m++)if(!(m>>start&1)){
                int d=__builtin_popcount((unsigned)m);
                for(int z=m;z;z&=z-1){
                    int v=__builtin_ctz((unsigned)z);
                    int prev=m^(1<<v); I g=0;
                    if(!prev)g=a[start][v];
                    for(int b=prev;b;b&=b-1){
                        int u=__builtin_ctz((unsigned)b);
                        g+=dp[prev][u]*a[u][v];
                    }
                    dp[m][v]=g;
                    tot[start][v][d]+=g;
                }
            }
        }
        cout<<"q d same cross0 cross1 anchor anchordiff twoanchors\n";
        for(int d=1;d<n;d++){
            I same=tot[1][2][d],L=tot[0][1][d],O=tot[0][q][d];
            I pos=tot[1][q+2][d],neg=tot[1][q+1][d];
            for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
                int num=(!(i%q))+(!(j%q));
                I pred=num==2?O:(num?L:(i/q==j/q?same:(a[i][j]==1?pos:neg)));
                assert(tot[i][j][d]==pred);
            }
            cout<<q<<" "<<d<<" "<<same<<" "<<pos<<" "<<neg<<" "<<L<<" "<<L-same<<" "<<O<<"\n";
        }
    }
}
