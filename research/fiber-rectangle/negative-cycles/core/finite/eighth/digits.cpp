// Exact lifting of U-only roots in an ordinary residue class. Link -lgmpxx -lgmp.
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <algorithm>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Z=mpz_class;
using V=vector<Z>;
static int p,B,n,width;
static Z M;
static V w,sq,kw,K,beta;
static Z mod(const Z&x){Z r;mpz_mod(r.get_mpz_t(),x.get_mpz_t(),M.get_mpz_t());return r;}
static Z inv(const Z&x){Z a;int ok=mpz_invert(a.get_mpz_t(),x.get_mpz_t(),M.get_mpz_t());assert(ok);return a;}
static Z power(int b,int k){Z a;mpz_ui_pow_ui(a.get_mpz_t(),b,k);return a;}
static Z pack(const Z* a,int m){
    Z u;
    auto buf=mpz_limbs_write(u.get_mpz_t(),m*width);
    for(int i=0;i<m;++i){
        auto t=a[i].get_mpz_t();
        int l=mpz_size(t);assert(l<=width&&mpz_sgn(t)>=0);
        if(l)mpn_copyi(buf,mpz_limbs_read(t),l);
        buf+=l;
        mpn_zero(buf,width-l);buf+=width-l;
    }
    mpz_limbs_finish(u.get_mpz_t(),m*width);return u;
}
// dest[i] += coefficient of x^(i-off) in the product on [lo,hi).
static void add(V&dest,int lo,int hi,int off,const Z* a,int na,const Z* b,int nb){
    if(!na||!nb)return;
    hi=min(hi,off+na+nb-1);lo=max(lo,off);
    if(hi<=lo)return;
    if(na*long(nb)<=2304){
        for(int i=lo;i<hi;i++){
            Z tmp;
            for(int j=max(0,i-off-nb+1);j<=min(na-1,i-off);j++)
                mpz_addmul(tmp.get_mpz_t(),a[j].get_mpz_t(),b[i-off-j].get_mpz_t());
            dest[i]=mod(dest[i]+tmp);
        }
        return;
    }
    Z u=pack(a,na)*pack(b,nb);
    int L=mpz_size(u.get_mpz_t());
    auto start=mpz_limbs_read(u.get_mpz_t());
    for(int i=lo;i<hi;i++){
        int st=width*(i-off);if(st>=L)break;
        int l=min(L-st,width);
        Z tmp;mpz_import(tmp.get_mpz_t(),l,-1,sizeof(mp_limb_t),0,GMP_NAIL_BITS,start+st);
        dest[i]=mod(dest[i]+tmp);
    }
}
static void ordinary(int l,int r){
    if(r==l+1){
        sq[l]=mod(sq[l]+(l?2:1)*w[l]);
        Z t=sq[l]*(l+2)*(2*l+1);
        if(mpz_odd_p(t.get_mpz_t())) t+=M;
        kw[l]=mod(-(t/2));return;
    }
    int mid=(l+r)/2;
    ordinary(l,mid);
    add(sq,mid,r,l,&w[l],mid-l,w.data(),min(mid,r-l));
    add(sq,mid,r,l,&w[l],mid-l,w.data(),min(l,r-l));
    add(w,mid,r,l+1,&w[l],mid-l,kw.data(),min(mid,r-l));
    add(w,mid,r,l+1,&kw[l],mid-l,w.data(),min(l,r-l));
    ordinary(mid,r);
}
static void init(){
    assert(p>2&&B>=2&&B<p&&n<=1000000);
    M=power(p,B);
    Z bound=Z(n)*M*M;
    width=mpz_size(bound.get_mpz_t());
    w=sq=kw=K=beta=V(n);w[0]=1;
    ordinary(0,n);
    add(K,0,n,0,w.data(),n,sq.data(),n);
    V v(n),dv(n);
    for(int i=0;i<n;i++){
        Z z=(i+2)*sq[i];if(mpz_odd_p(z.get_mpz_t()))z+=M;
        v[i]=mod(z/2); dv[i]=mod((i+1)*v[i]);
    }
    // beta=(W^2 (WW')' - (WW')^2/2)/x.
    add(beta,0,n,0,v.data(),n,v.data(),n);
    for(auto& b:beta){if(mpz_odd_p(b.get_mpz_t()))b+=M;b=mod(-(b/2));}
    add(beta,0,n,0,sq.data(),n,dv.data(),n);
}
static V z,A,den;
static int m;
static void rec(int l,int r){
    if(r==l+1){
        if(l){
            long i=m-l;
            z[l]=mod(A[l]*2*i*i*(i+1)*den[l]);
        }
        return;
    }
    int h=(l+r)/2;
    rec(l,h);
    add(A,h,r,l+1,&z[l],h-l,K.data(),r-l-1);
    rec(h,r);
}
// z[d] is the reversed coefficient scaled by p^floor(d/p).
static Z eval(int j,int q){
    m=j+p*q;z=A=V(m);z[0]=1;
    Z val;
    for(int block=0;block<=q;block++){
        int l=block*p,r=min(l+p,m);
        rec(l,r);
        val*=p;
        for(int d=l;d<r;d++)val+=z[d]*beta[m-d-1];
        if(block==q)break;
        // Edges crossing one or more block boundaries.
        V tmp(m-l);
        add(tmp,p,m-l,1,&z[l],p,K.data(),m-l-1);
        Z scale=1;
        for(int d=r;d<m;d++){
            A[d]=mod(A[d]+scale*tmp[d-l]);
            if(d%p==0)scale*=p;
        }
    }
    return mod(val*inv(z[p*q]));
}
int main(int argc,char**argv){
    assert(argc==4);
    p=atoi(argv[1]);int j=atoi(argv[2]);B=atoi(argv[3]);
    assert(p<=16000&&j>=1&&j<=p-2);
    for(int a=2;a*a<=p;a++)assert(p%a!=0);
    n=j+p*(B-1);init();den=V(n);
    for(int i=1;i<n;i++)den[i]=inv(i%p?i:i/p);
    cout<<p<<" "<<j<<" "<<B;
    for(int q=0;q<B;q++)cout<<" "<<eval(j,q);
    cout<<endl;
}
