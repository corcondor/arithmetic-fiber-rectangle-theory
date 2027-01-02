// Exact integer signs for the small weights in all-depths.md.
// g++ -O3 -std=c++17 finite.cpp -lgmpxx -lgmp -o finite && ./finite
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
using Z=mpz_class;
constexpr int top=68;
Z binom[top+1][top+1], g[top+1], h[top+1], v[top+1], w[top+1];
Z power(unsigned i,unsigned d){
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(),i,d);
    return z;
}
int main(){
    for(int n=0;n<=top;n++){
        binom[n][0]=binom[n][n]=1;
        for(int j=1;j<n;j++)binom[n][j]=binom[n-1][j]+binom[n-1][j-1];
    }
    long pairs=0,signs=0;
    for(int d=2;d<=top;d+=2){
        int s=d+2;
        g[1]=1;
        for(int M=1;M<=d;M++){
            w[M]=power(M,d);
            if(M==1) continue;
            g[M]=0;
            for(int i=1;i<M;i++)
                g[M]+=2*binom[M-2][i-1]*(2*(M-i)-s*i)*w[i]*g[i]*g[M-i];
        }
        // 10d >= 2m log(4m) for m<=d<=32.
        int low=d<=32?2-d:2;
        int high=d<=32?10*d:d-2;
        for(int T=low;T<=high;T+=2){
            if(T==0)continue;
            ++pairs;
            for(int i=1;i<=d;i++) h[i]=power(i,d+T)*g[i];
            for(int n=1;n<d;n++){
                for(int M=n+1;M<=d;M++){
                    v[M]=h[M];
                    for(int i=n;i<M;i++){
                        int l=M-i;
                        Z K=(s*i+(T-2)*l)*w[M]-(2*i+(T-2)*l)*w[l];
                        v[M]+=2*K*binom[M-n-1][i-n]*h[i]*g[l];
                    }
                }
                for(int M=n+1;M<=d;M++)h[M].swap(v[M]);
                int want=T>n && n%2 ? -1:1;
                if(sgn(h[n+1])!=want){
                    std::cerr<<"failure "<<d<<" "<<T<<" "<<n+1<<"\n";
                    return 1;
                }
                ++signs;
            }
        }
    }
    std::cout<<"Integer recurrence: "<<pairs<<" weight pairs, "<<signs<<" signs.\n";
}
