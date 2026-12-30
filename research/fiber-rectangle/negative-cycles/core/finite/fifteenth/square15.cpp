// Original single bracket at index m=2p+r modulo p^2, using scaled reversal.
// From fourteenth/square.cpp with wide products and a larger range.
// GCC or Clang with unsigned __int128 and 64-bit unsigned long long.
#include <cassert>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using Z=unsigned long long;
using W=unsigned __int128;
using V=std::vector<Z>;

Z power(Z b,Z e,Z M) {
    Z a=1;
    for(;e;e>>=1,b=W(b)*b%M) if (e&1) a=W(a)*b%M;
    return a;
}

Z square(int p,int r) {
    assert(5<=p && p<=200000 && 1<=r && r<=p-2);
    for(int i=2;i*i<=p;++i) assert(p%i);
    const int m=2*p+r;
    const Z M=Z(p)*p,half=(M+1)/2;
    V F(m),T(m),H(m),K(m+1),z(m),v(m),dv(m);
    F[0]=1;
    for(int j=0;j<m;++j) {
        W a=0,b=0,c=0;
        for(int i=0;i<j;++i) a+=W(F[i])*H[j-i-1];
        if(j) F[j]=a%M;
        for(int i=0;i<=j;++i) b+=W(F[i])*F[j-i];
        T[j]=b%M;
        v[j]=W(j+2)*T[j]%M*half%M;
        dv[j]=(j+1)*v[j]%M;
        H[j]=(M-(2*j+1)*v[j]%M)%M;
        for(int i=0;i<=j;++i) c+=W(F[i])*T[j-i];
        K[j+1]=c%M;
    }
    z[0]=1;
    Z unit=1;
    for(int j=1;j<m;++j) {
        const int q=(j-1)/p, t=j%p?j:j/p;
        unit=unit*t%M;
        W a=0,b=0;
        for(int i=q*p;i<j;++i) a+=W(z[i])*K[j-i];
        if(q) for(int i=(q-1)*p;i<q*p;++i) b+=W(z[i])*K[j-i];
        Z c=(a+p*b)%M;
        Z g=2ULL*(m-j)*(m-j)*(m-j+1)%M;
        Z inv=power(t,M-p-1,M);
        assert(t*inv%M==1);
        z[j]=W(c)*g%M*inv%M;
    }
    W a=0;
    for(int i=p;i<m;++i) {
        int j=m-1-i;
        W b=0,c=0;
        for(int l=0;l<=j;++l) {
            b+=W(T[l])*dv[j-l];
            c+=W(v[l])*v[j-l];
        }
        Z beta=(b%M+M-(c%M)*half%M)%M;
        a+=W(z[i])*beta*(i<2*p?p:1);
    }
    Z s=a%M;
    return W(s)*unit%M*(m+1)%M*power(4,m-1,M)%M;
}

int main() {
    int p,r;
    while (std::cin>>p>>r) std::cout<<square(p,r)<<"\n";
}
