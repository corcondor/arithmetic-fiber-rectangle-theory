// Direct lifting of the exceptional 11-adic root. C++17 and GMP.
// Exact packed multiplication and ordinary series adapted from ../eighth/digits.cpp.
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
static V z,A,den;
#include <ctime>

static int vf(int a){int t=0;while(a){a/=11;t+=a;}return t;}
static int loss(int i){return vf(16+22*i)-i-vf(i);}
static int last_term(int digits){
    int i=0;while(i+vf(i)-(17+22*i)/30<digits)i++;
    return i-1;
}
static int L;
static V P,ipow,facunit;
static Z target,point;
static void setup(int digits){
    p=11;L=last_term(digits);n=17+22*L;
    int guard=0;
    for(int i=0;i<=L;i++)guard=max(guard,loss(i));
    B=digits+guard;
    target=power(11,digits);
    M=power(11,B);
    Z bound=Z(n)*M*M;
    width=mpz_size(bound.get_mpz_t());
    w=sq=kw=K=beta=V(n);w[0]=1;
    ordinary(0,n);
    add(K,0,n,0,w.data(),n,sq.data(),n);
    V v(n),dv(n);
    for(int i=0;i<n;i++){
        Z t=Z(i+2)*sq[i];if(mpz_odd_p(t.get_mpz_t()))t+=M;
        v[i]=mod(t/2);dv[i]=mod((i+1)*v[i]);
    }
    add(beta,0,n,0,v.data(),n,v.data(),n);
    for(auto& b:beta){if(mpz_odd_p(b.get_mpz_t()))b+=M;b=mod(-(b/2));}
    add(beta,0,n,0,sq.data(),n,dv.data(),n);
    P=V(vf(n)+2);P[0]=1;
    for(int i=1;i<(int)P.size();i++)P[i]=P[i-1]*11;
    ipow=facunit=den=V(n+1);facunit[0]=1;
    for(int i=1;i<=n;i++){
        int b=i;while(b%11==0)b/=11;
        den[i]=inv(b);ipow[i]=i/b;
        facunit[i]=mod(b*facunit[i-1]);
    }
}
// z[d] = 11^vf(d) [x^d] z, where vf(d) = v_11(d!).
static void solve(int a,int b){
    if(b-a==1){
        if(a){
            Z j=point-a;
            z[a]=mod(mod(mod(2*j*j)*(j+1))*mod(den[a]*A[a]));
        }
        return;
    }
    int h=(a+b)/2;
    solve(a,h);
    int top=vf(h-1);
    V left(h-a),tmp(b-h);
    for(int i=a;i<h;i++){
        int j=top-vf(i);
        if(j<B)left[i-a]=j?mod(z[i]*P[j]):z[i];
    }
    add(tmp,0,b-h,a+1-h,left.data(),h-a,K.data(),b-1-a);
    for(int d=h;d<b;d++){
        int j=vf(d-1)-top;
        if(j<B)A[d]=mod(A[d]+P[j]*tmp[d-h]);
    }
    solve(h,b);
}
static Z sample(int i){
    int d=17+22*i;
    Z v;
    for(int j=0;j<d;j++){
        if(j&&j%11==0){v*=ipow[j];if(j%88==0)v=mod(v);}
        mpz_addmul(v.get_mpz_t(),z[j].get_mpz_t(),beta[d-j-1].get_mpz_t());
    }
    v=mod(v);
    int e=loss(i);assert(e>=0&&e<B&&v%P[e]==0);
    Z pow5;mpz_powm_ui(pow5.get_mpz_t(),Z(5).get_mpz_t(),i,M.get_mpz_t());
    return mod(v/P[e]*facunit[i]*inv(pow5))%target;
}
static Z value(const Z&q){
    point=mod(17+22*q);z=A=V(n);z[0]=1;
    solve(0,n);
    Z sum;
    for(int i=0;i<=L;i++){
        Z a,b,t=L-q;
        mpz_bin_ui(a.get_mpz_t(),q.get_mpz_t(),i);
        mpz_bin_ui(b.get_mpz_t(),t.get_mpz_t(),L-i);
        sum+=(a%target)*(b%target)*sample(i);
    }
    return (sum%target+target)%target;
}
int main(int argc,char**argv){
    assert(argc==2);
    int maxdigits=atoi(argv[1]);assert(1<=maxdigits&&maxdigits<=2048);
    Z q=3;
    cout<<"digits 1 q 3 m 83 modulus 242"<<endl;
    for(int j=1;j<maxdigits;){
        int d=min(2*j,maxdigits);
        setup(d);
        cerr<<"B "<<d<<" cutoff "<<L<<" guard "<<B-d<<" time "<<double(clock())/CLOCKS_PER_SEC<<endl;
        Z h=power(11,j),f0=value(q),f1=value(q+h);
        assert(f0%h==0&&f1%h==0);
        Z slope=(f1-f0)/h;
        assert(mpz_fdiv_ui(slope.get_mpz_t(),11)==5);
        q=mod(q-f0*inv(slope))%target;
        cout<<"digits "<<d<<" q "<<q<<" m "<<17+22*q<<" modulus "<<22*target<<endl;
        if(d==8)assert(q==73080417);
        j=d;
        cerr<<"time "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
}
