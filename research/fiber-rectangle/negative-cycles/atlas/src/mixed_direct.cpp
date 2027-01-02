// Direct simple-cycle sums evaluated on the Boolean cube of active axes.
// The geometric action makes every exponent even. Inclusion-exclusion
// leaves in length 2s only the term in which each of s directions occurs twice.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=int64_t;
using M=array<array<int,16>,16>;
// List each simple cycle at its least vertex. Divide by its two orientations.
I cycles(int r,int t,const M &w){
    assert(r<=14&&t<=10);
    I z=0;
    for(int first=0;first<=r-t;first++){
        int n=r-1-first;
        int full=(1<<n)-1;
        vector<I>a((1<<n)*n,0);
        for(int i=0;i<n;i++)a[(1<<i)*n+i]=w[first][first+i+1];
        for(int mask=1;mask<=full;mask++){
            int k=__builtin_popcount(mask);
            if(k>=t)continue;
            for(int x=mask;x;x&=x-1){
                int i=__builtin_ctz(x);
                I v=a[mask*n+i];
                if(!v)continue;
                if(k+1==t)z+=v*w[first+i+1][first];
                else for(int y=full^mask;y;y&=y-1){
                    int j=__builtin_ctz(y);
                    a[(mask|(1<<j))*n+j]+=v*w[first+i+1][first+j+1];
                }
            }
        }
    }
    assert(z%2==0);
    return z/2;
}
I at(int r,int s,int pivot,int neg){
    int n=s-pivot;
    assert(s<=5 && s>=2);
    I z=0;
    for(int mask=1;mask<(1<<s);mask++){
        M w{};
        for(int i=0;i<s;i++)if((mask>>i)&1){
            int a=2*i;
            for(int j=0;j<r;j++)if(j/2!=i){
                int sign=(i<neg && j/2==n)?-1:1;
                w[a][j]+=sign;w[j][a]+=sign;
                w[a+1][j]-=sign;w[j][a+1]-=sign;
            }
        }
        z+=((s-__builtin_popcount(mask))&1?-1:1)*cycles(r,2*s,w);
    }
    return z;
}
int main(){
    for(int s=2;s<=5;s++)for(int r=2*s;r<=min(14,2*s+5);r++){
        cout<<r<<" "<<s<<" 0 0 "<<at(r,s,0,0)<<endl;
    }
    for(int s:{3,5})for(int p=0;p<=1;p++){
        int r=3*s-1;
        for(int b=1;b<=s-p;b++)cout<<r<<" "<<s<<" "<<p<<" "<<b<<" "<<at(r,s,p,b)<<endl;
    }
}