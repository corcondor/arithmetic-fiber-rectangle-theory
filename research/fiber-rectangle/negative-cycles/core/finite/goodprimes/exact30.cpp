// Copy of ../eighth/exact.cpp with the range limit raised from 16,000 to 30,000, used to recheck
// the twin pairs above 16,000 in twins.txt. Three lines differ from the original: the two limits,
// and the block size B for p > 16,384, which only the AVX-512 VNNI path uses; the assertion on B
// is kept. Overflow check for p <= 30,000: the int expressions i*(n-i)+2*d*d equal n*n/4+7*d*d/4
// with n <= p+1 and |d| < n, so they stay below 2*(p+1)^2 < 1.9e9 < 2^31; products of two centred
// residues are at most (p/2)^2; every 64-bit sum stays below p^4 <= 8.1e17.
// Same output as the original for 5 <= p <= 1500.
// C++17. Exact original roots via W and interpolation.
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using Z=long long;
using std::vector;
using S=short;
#ifdef __AVX512VNNI__
#include <immintrin.h>
#endif
static int mod(Z x,int p){Z r=x%p;return r<0?r+p:r;}
static S center(Z x,int p){Z r=x%p;if(r>p/2)r-=p; if(r<-(p/2))r+=p;return S(r);}
template<int B> static inline Z dot(const S *x, const S *k, int n){
#ifdef __AVX512VNNI__
    __m512i r=_mm512_setzero_si512();
    for(int i=0;i<n;i+=B){
        __m512i r0=_mm512_setzero_si512(),r1=r0,r2=r0,r3=r0;
        int top=std::min(i+B,n),j=i;
        for(;j+96<top;j+=128){
            r0=_mm512_dpwssd_epi32(r0,_mm512_loadu_si512(x+j+0),_mm512_loadu_si512(k+j+0));
            r1=_mm512_dpwssd_epi32(r1,_mm512_loadu_si512(x+j+32),_mm512_loadu_si512(k+j+32));
            r2=_mm512_dpwssd_epi32(r2,_mm512_loadu_si512(x+j+64),_mm512_loadu_si512(k+j+64));
            r3=_mm512_dpwssd_epi32(r3,_mm512_loadu_si512(x+j+96),_mm512_loadu_si512(k+j+96));
        }
        if(j+0<top) r0=_mm512_dpwssd_epi32(r0,_mm512_loadu_si512(x+j+0),_mm512_loadu_si512(k+j+0));
        if(j+32<top) r1=_mm512_dpwssd_epi32(r1,_mm512_loadu_si512(x+j+32),_mm512_loadu_si512(k+j+32));
        if(j+64<top) r2=_mm512_dpwssd_epi32(r2,_mm512_loadu_si512(x+j+64),_mm512_loadu_si512(k+j+64));
        auto s=_mm512_add_epi32(_mm512_add_epi32(r0,r1),_mm512_add_epi32(r2,r3));
        r=_mm512_add_epi64(r,_mm512_cvtepi32_epi64(_mm512_castsi512_si256(s)));
        r=_mm512_add_epi64(r,_mm512_cvtepi32_epi64(_mm512_extracti64x4_epi64(s,1)));
    }
    return _mm512_reduce_add_epi64(r);
#else
    Z r=0;for(int j=0;j<n;j++)r+=x[j]*k[j];return r;
#endif
}
bool prime(int p){for(int i=2;i*i<=p;i++)if(p%i==0)return false;return p>1;}
template<int B> void test(int p){
    assert(5<=p && p<=30000 && Z(p/2)*(p/2)*(B/16)<(Z(1)<<31));
    vector<Z> sq(2*p+1),inv(p),g(p+1),a(p+1);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=p-p/i*inv[p%i]%p;
    for(int i=0;i<=2*p;i++)sq[i]=Z(i)*i%p;
    a[1]=1;
    for(int n=2;n<=p;n++){
        Z s=0;
        for(int i=1;i<n;++i){
            int d=2*i-n;
            s+=a[i]*a[n-i]*((i*(n-i)+2*d*d)%p);
        }
        a[n]=(p-2*n*(s%p)*inv[n-1]%p)%p;
    }
    Z gamma=0,fac=1;
    for(int i=1;i<=p;i++){g[i]=fac*a[i]%p;fac=fac*i%p;}
    for(int i=1;i<=p;i++){
        int d=2*i-p-1;
        gamma+=(i%2?1:-1)*g[i]*g[p+1-i]*((i*(p+1-i)+2*d*d)%p);
    }
    gamma=(2*p-2*(gamma%p))%p;
    vector<Z> w(p+1),w2(p+2),y(p+1),b(p+1),u(p),lam(p);
    vector<S> k(p+32),z(p+32),f(2*p+1);
    for(int i=0;i<=2*p;i++)f[i]=center(2*sq[i]*(i+1),p);
    w[1]=1;
    for(int n=1;n<=p;n++){
        Z s=0;
        for(int i=1;i<n;i++)s+=w[i]*y[n-i];
        if(n>=2)w[n]=mod(s,p);
        s=0;
        for(int i=1;i<=n;i++)s+=w[i]*w[n+1-i];
        w2[n+1]=s%p;
        b[n]=(n+1)*inv[2]%p*w2[n+1]%p;
        y[n]=mod((1-2*n)*b[n],p);
        s=0;
        for(int i=1;i<=n;i++)s+=w[i]*w2[n+2-i];
        k[p-n]=center(s,p);
    }
    for(int t=0;t<2;t++){
        for(int n=1;n<=p;n++)y[n]=n*b[n]%p;
        for(int n=1;n<=p;n++){
            Z s=0;
            for(int i=1;i<=n;i++)s+=w[i]*y[n+1-i];
            b[n]=s%p;
        }
    }
    // Reverse coefficients through degree p and read off all initial residues by the same left eigenvectors.
    int degree=p-(p+1)/3;
    for(int i=1;i<=p-2;i++)b[i]=b[i]*inv[i+1]%p;
    z[0]=1;
    for(int j=1;j<=p-2;j++){
        int depth=j<p-degree?j-1:p-1;
        for(int d=1;d<=depth;d++){
            Z c=dot<B>(z.data(),k.data()+p-d,d);
            z[d]=center((f[p+j-d]*inv[d])%p*c,p);
        }
        Z value=0;
        for(int i=1;i<=j;i++)value+=z[j-i]*b[i];
        u[j]=mod(value*(j+1),p);
        if(depth==p-1)lam[j]=mod(-4*f[j]*dot<B>(z.data(),k.data(),p),p);
    }
    vector<Z> row(degree+1);
    for(int i=1;i<=degree;i++)row[i]=lam[p-i];
    Z invfac=1;
    for(int s=1;s<=degree;s++){
        invfac=invfac*inv[s]%p;
        for(int i=0;i<=degree-s;i++)row[i]=mod(row[i+1]-row[i],p);
    }
    Z lead=mod((degree%2?-1:1)*row[0]*invfac,p);
    assert(lead!=0);
    for(int j=degree+1;j<p;j++){
        for(int i=1;i<=degree;i++){row[i]+=row[i-1];if(row[i]>=p)row[i]-=p;}
        lam[p-j]=row[degree];
    }

    std::cout<<p<<" "<<gamma<<" "<<degree<<" "<<lead;
    for(int j=1;j<p-1;j++) if(!u[j]) std::cout<<" "<<j;
    std::cout<<" |";
    for(int j=1;j<p-1;j++) if(!lam[j]) std::cout<<" "<<j;
    std::cout<<std::endl;
}
int main(int argc,char**argv){
    int lo=argc>1?std::atoi(argv[1]):5, hi=argc>2?std::atoi(argv[2]):5000;
    if(lo<5 || hi>30000 || lo>hi)return 1;
    for(int i=lo;i<=hi;i++) if(prime(i)){
        if(i<=8192)test<2048>(i);
        else if(i<=11584)test<1024>(i);
        else if(i<=16384)test<512>(i);
        else if(i<=23170)test<256>(i);
        else test<128>(i);
    }
}
