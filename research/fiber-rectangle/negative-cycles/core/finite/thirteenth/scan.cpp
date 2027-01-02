// Signed block dot product adapted from ../eighth/exact.cpp.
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

#include <string>
#include <sstream>
#include <algorithm>
using namespace std;
struct Vec{
    vector<S> a,b;
    int n;
    Vec(int n):a(n+33),b(n+33),n(n){}
    void set(int i,S s){a[i]=b[n-i]=s;}
};
template<int B> string scan(int p,const vector<int>&rs,bool anchors){
    assert(5<=p && p<=32000 && Z(p/2)*(p/2)*(B/16)<(Z(1)<<31));
    ostringstream out;
    int n=anchors?p:2*p;
    Vec F(n),T(n),H(n),K(n);
    for(int i=0;i<n;i++){
        F.set(i,i?center(dot<B>(F.a.data(),H.b.data()+n-i+1,i),p):1);
        T.set(i,center(dot<B>(F.a.data(),F.b.data()+n-i,i+1),p));
        H.set(i,center(-((i+2LL)*(2*i+1)%p)*T.a[i]*((p+1)/2),p));
        K.set(i+1,center(dot<B>(T.a.data(),F.b.data()+n-i,i+1),p));
    }
    if(anchors){
        vector<int> inv(p);inv[1]=1;
        for(int i=2;i<p;i++)inv[i]=p-p/i*inv[p%i]%p;
        out<<p;
        for(int r=1;r<=24;r++){
            assert(p>25);
            vector<S> z(p+33);z[0]=1;
            for(int i=1;i<p;i++){
                Z f=2LL*(r-i)*(r-i)*(r-i+1);
                z[i]=center((f%p*inv[i]%p)*(dot<B>(z.data(),K.b.data()+n-i,i)%p),p);
            }
            int c=mod(dot<B>(z.data(),K.b.data(),p),p);
            if(!c)out<<" "<<r;
        }
        out<<"\n";
    }else for(int r:rs){
        assert(r>=1&&r<=p-2);
        Z f=2LL*r*r*(r+1)%p;
        Vec u(n),v(n),g(n);g.set(0,1);
        for(int i=1;i<=n;i++){
            u.set(i,center(dot<B>(g.a.data(),K.b.data()+n-i,i),p));
            v.set(i,center(Z(i)*u.a[i]+f*(dot<B>(u.a.data(),u.b.data()+n-i,i+1)%p),p));
            S w=center(Z(i)*v.a[i]+f*(dot<B>(v.a.data(),u.b.data()+n-i,i+1)%p),p);
            g.set(i,center(-2*((3LL*r*r+2*r)*u.a[i]-(3*r+1)*v.a[i]+w),p));
        }
        assert(u.a[1]==u.a[p]);
        out<<p<<" "<<r<<" "<<mod(u.a[n]-u.a[2],p)<<"\n";
    }
    return out.str();
}
int main(int argc,char**argv){
    bool anchors=argc==3;
    vector<pair<int,vector<int>>> tasks;
    if(anchors){
        int lo=atoi(argv[1]),hi=atoi(argv[2]);
        assert(lo>=29&&hi<=32000&&lo<=hi);
        for(int p=lo;p<=hi;p++)if(prime(p))tasks.push_back({p,{}});
    }else{
        assert(argc==1);
        int p,r;
        while(cin>>p>>r){
            if(tasks.empty() || tasks.back().first!=p)tasks.push_back({p,{}});
            tasks.back().second.push_back(r);
        }
    }
    vector<string> result(tasks.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<(int)tasks.size();++i){
        int p=tasks[i].first;
        auto &rs=tasks[i].second;
        result[i]=p<=8192?scan<2048>(p,rs,anchors):p<=11584?scan<1024>(p,rs,anchors):
           p<=16384?scan<512>(p,rs,anchors):p<=23168?scan<256>(p,rs,anchors):scan<128>(p,rs,anchors);
    }
    for(const auto &s:result)cout<<s;
}
