// Test both path-layer identities using the complete signed path matrix.
// First use the combinatorial formula for each layer. Then compare it with
// a full signed path DP on the complete base, without any path contractions.
#include <cstdint>
#include <array>
#include <iostream>
#include <algorithm>
#include <vector>
#include <map>
#include <set>
#include <cassert>
using namespace std;
using I=int64_t;
using Row=array<I,19>;
int parity(int x){return __builtin_popcount(unsigned(x))&1;}
void test(int m,int l,int r,int pad){
    int n=m+l+r+pad;
    assert(n<=18&&!(l%2)&&!(r%2)&&m>=3);
    int K=(m-1)/2;
    int a[19][19]={};
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        bool neg=(j<m&&j==i+1)||(i==0&&m<=j&&j<m+l)||
            (i==m-1&&m+l<=j&&j<m+l+r);
        a[i][j]=a[j][i]=1-2*neg;
    }
    vector<vector<Row>> P(n,vector<Row>(n));
    for(int start=0;start<n;start++){
        vector<Row> dp(1<<n);
        for(int mask=1;mask<(1<<n);mask++)if(!(mask>>start&1)){
            int d=__builtin_popcount((unsigned)mask);
            if(d>K+2)continue;
            for(int z=mask;z;z&=z-1){
                int v=__builtin_ctz((unsigned)z),prev=mask^(1<<v);
                I x=prev?0:a[start][v];
                for(int q=prev;q;q&=q-1){
                    int u=__builtin_ctz((unsigned)q);
                    x+=dp[prev][u]*a[u][v];
                }
                dp[mask][v]=x;
                if(v>start)P[start][v][d]+=x;
            }
        }
    }
    vector<map<vector<int>,I>> group(K+2);
    vector<long long> equal(K+2,0);
    vector<map<vector<int>,I>> doublegroup(K+2);
    vector<int> eq2(K+2,0);
    set<vector<I>> images;
    for(int id=0;id<(1<<m);id++){
        int z[19], T=0;
        for(int i=0;i<n;i++){
            z[i]=1-2*(i<m?(id>>i&1):int((i-m)%2));
            T+=z[i];
        }
        vector<int> key{T};vector<I> v;
        int L=0,R=0;
        for(int d=1;d<=K+2;d++){
            I S=0;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)S+=z[i]*z[j]*P[i][j][d];
            v.push_back(S);
            int C=0;
            for(int i=0;i<m-d;i++)C+=z[i]*z[i+d];
            I x=S-(I(1)<<d)*(1-2*(d%2))*C;
            int t=d-2;
            if(t>=0){
                I w=(l-1)*(T-2*L)*z[t]+(r-1)*(T-2*R)*z[m-1-t];
                x-=(I(1)<<(d-1))*(1-2*((d-1)%2))*w;
            }
            auto ins=group[d-1].emplace(key,x);
            if(!ins.second)equal[d-1]++;
            if(ins.first->second!=x){
                cerr<<"m,l,r,pad "<<m<<" "<<l<<" "<<r<<" "<<pad<<" d "<<d<<" id "<<id
                    <<" x "<<x<<" orig "<<ins.first->second<<endl;
                abort();
            }
            key.push_back(C);
            if(t>=0){
                L+=z[t];R+=z[m-1-t];
                key.push_back(z[t]);key.push_back(z[m-1-t]);
            }
        }
        // For d=t+3 subtract the explicit residual polynomial.
        int E1=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(a[i][j]<0)E1+=z[i]+z[j];
        auto cs=[&](int d){
            int C=0;
            for(int i=0;i<m-d;i++)C+=z[i]*z[i+d];
            return C;
        };
        for(int t=1;2*t+4<=m;t++){
            int d=t+3; // t outer signs at both ends already known
            I S=0;
            for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)S+=z[i]*z[j]*P[i][j][d];
            I val=4*cs(t+3)+2*(t+3)*cs(t+2);
            vector<int> use{T};
            for(int i=1;i<=t+1;i++)use.push_back(cs(i));
            for(int u=0;u<2;u++){
                auto bit=[&](int j){return u?z[m-1-j]:z[j];};
                int a=u?r:l,b=a-1,Z=bit(t),W=bit(t+1),H=0,J=0;
                for(int i=0;i<t;i++){
                    use.push_back(bit(i));H+=bit(i);J+=i*bit(i);
                }
                int R=b*(-2*(t+1)*T+(6*t+4)*H-2*J);
                int A=-T+2*H+b*E1-b*(3*H-bit(0))-a*b*bit(0);
                val+=(n-t-3)*b*(T-2*H)*Z+R*Z-2*(b*W*(T-2*H-2*Z)+A*Z);
            }
            I x=S-val*(I(1)<<(t+1))*(1-2*((t+1)%2));
            auto ins=doublegroup[t].emplace(use,x);
            if(!ins.second)eq2[t]++;
            if(ins.first->second!=x){
                cerr<<"second m,l,r,pad "<<m<<" "<<l<<" "<<r<<" "<<pad<<" d "<<d<<" id "<<id
                    <<" x "<<x<<" orig "<<ins.first->second<<endl;
                abort();
            }
        }
        images.insert(v);
    }
    cout<<"m "<<m<<" leaves "<<l<<","<<r<<" padding "<<pad<<" words "<<(1<<m)
        <<" prefixes "<<images.size()<<" identical residuals by length";
    for(auto w:equal)cout<<" "<<w;
    cout<<" two-step";for(int t=1;2*t+4<=m;t++)cout<<" "<<eq2[t];
    cout<<endl;
}
int main(){
    for(int m=5;m<=14;m++)test(m,4,0,0);
    test(7,2,4,1);
    test(8,4,2,2);
    test(10,4,0,1);
    test(11,0,2,1);
    test(12,4,2,0);
    test(14,2,0,0);
    test(15,0,0,0);
    cout<<"PASS"<<endl;
}
