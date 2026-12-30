// First Newton resonance for p<65536. See scan.md.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <cassert>
#include <vector>
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#ifdef __AVX512BW__
#include <immintrin.h>
#endif
using namespace std;
using I=long long;
using S=short;
inline I dot(const S *x,const S *y,int n){
#ifdef __AVX512BW__
    __m512i a=_mm512_setzero_si512(),b=a;
    for(int j=0;j<n;j+=32){
        auto d=_mm512_madd_epi16(_mm512_loadu_si512(x+j),_mm512_loadu_si512(y+j));
        a=_mm512_add_epi64(a,_mm512_cvtepi32_epi64(_mm512_castsi512_si256(d)));
        b=_mm512_add_epi64(b,_mm512_cvtepi32_epi64(_mm512_extracti64x4_epi64(d,1)));
    }
    return _mm512_reduce_add_epi64(_mm512_add_epi64(a,b));
#else
    I ans=0;
    for(int j=0;j<n;++j) ans+=I(x[j])*I(y[j]);
    return ans;
#endif
}
inline int cen(I x,int p){
    int t=x%p;
    if(t>p/2)t-=p;
    if(t<-p/2)t+=p;
    return t;
}
bool prime(int x){
    for(int j=2;j*j<=x;++j)if(x%j==0)return false;
    return x>=2;
}
int legendre(int a,int q){
    I b=a%q,c=1;
    for(int v=q/2;v;v/=2,b=b*b%q)if(v%2)c=c*b%q;
    return cen(c,q);
}
int solve(int p,int r,int k){
    int N=k*p;
    assert(1<=r&&r<p-1&&N<=131072&&p<65536);
    vector<S> a(N+33),b(N+33),J(N+33),u(N+33),v(N+33);
    vector<int> inv(p);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=p-I(p/i)*inv[p%i]%p;
    a[0]=b[N]=1;
    u[0]=cen(r,p);
    for(int n=1;n<=N;++n){
        I z=dot(a.data()+1,b.data()+N-n+1,n-1);
        b[N-n]=a[n]=cen(-I(n)*(2*n-1)*I(a[n-1])-z,p);
        I ju=dot(u.data(),b.data()+N-n+1,n);
        I jc=dot(J.data(),b.data()+N-n,n);
        I vc=dot(v.data(),b.data()+N-n,n);
        J[n]=cen(2LL*(n+r)*cen(ju,p)-jc,p);
        I h=cen((n+r)*I(J[n])+vc,p);
        if(n%p==0){
            if(n==N){
                int f=cen(2LL*r*r*(r+1),p);
                return (cen(h*inv[(f+p)%p],p)+p)%p;
            }
            assert(h==0);
        }else{
            I y=cen(-h*inv[n%p],p);
            v[n]=-h;
            u[n]=cen((n+r)*y,p);
        }
    }
    abort();
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    int lo=atoi(argv[1]),hi=atoi(argv[2]),r=atoi(argv[3]),sign=atoi(argv[4]);
    assert(5<=lo&&lo<=hi&&hi<65536&&1<=r&&r<lo-1&&abs(sign)<=1);
    vector<int> ps;
    for(int p=lo;p<=hi;p++)if(prime(p)&&(!sign||legendre(p,167)*legendre(p,193)==sign))ps.push_back(p);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<(int)ps.size();++i){
        int p=ps[i],x=solve(p,r,1),y=x?-1:solve(p,r,2);
        #pragma omp critical
        {printf("%d %d %d %d\n",p,r,x,y);fflush(stdout);}
    }
}
