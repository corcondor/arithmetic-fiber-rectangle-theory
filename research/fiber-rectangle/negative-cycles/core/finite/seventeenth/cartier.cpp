// Polynomial interpolation certificates in fixed characteristics.
// Compile with -O3 -std=c++17 -march=native, link -lgmpxx -lgmp.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main previous_unused_main
#include "../twelfth/states.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
#include <gmpxx.h>
#include <numeric>
using vec=vector<int>;
int md(int64_t x){x%=p;return x<0?x+p:x;}

// Exactly multiply polynomials with reduced coefficients. GMP sees one 32-bit slot per coefficient.
vec con(const int*a,int n,const int*b,int m){
 if(!n||!m)return {};
 assert(1LL*min(n,m)*(p-1)*(p-1)<(1LL<<32));
 vector<uint32_t> tmp(n+m);
 if(1LL*n*m<5000 && n<5000&&m<5000){
  for(int i=0;i<n;i++)for(int j=0;j<m;j++)tmp[i+j]+=a[i]*b[j];
 }else{
  mpz_class A,B;
  mpz_import(A.get_mpz_t(),n,-1,4,0,0,a);
  mpz_import(B.get_mpz_t(),m,-1,4,0,0,b);
  A*=B;
  assert(mpz_sizeinbase(A.get_mpz_t(),2)<=size_t(32)*(n+m-1));
  mpz_export(tmp.data(),nullptr,-1,4,0,0,A.get_mpz_t());
 }
 vec c(n+m-1);for(size_t j=0;j<c.size();j++)c[j]=tmp[j]%p;return c;
}
void accumulate(vec&dest,int l,int r,const vec&A,int i,int n,const vec&B,int m,int shift=0){
 auto z=con(A.data()+i,n,B.data(),m);
 for(int j=l;j<r&&j<i+shift+int(z.size());j++)dest[j]=md(dest[j]+z[j-i-shift]);
}
void FF(int l,int r,vec&f,vec&g,vec&k){
 if(r-l==1){k[l]=md(k[l]+(l?2*f[l]:1));g[l]=md(-1LL*(l+2)*(2*l+1)%p*k[l]*((p+1)/2));return;}
 int m=(l+r)/2;FF(l,m,f,g,k);
 accumulate(k,m,r,f,l,m-l,f,min(m,r-l));
 accumulate(k,m,r,f,l,m-l,f,min(l,r-l));
 accumulate(f,m,r,f,l,m-l,g,min(m,r-l),1);
 accumulate(f,m,r,g,l,m-l,f,min(l,r-l),1);
 FF(m,r,f,g,k);
}
void fixed(int l,int r,vec&a,vec&b,const vec&K,int t){
 if(r-l==1){b[l]=md(-2LL*(l+t)*(l+2*t+1)*a[l]);return;}
 int m=(l+r)/2;
 fixed(l,m,a,b,K,t);
 accumulate(a,m,r,b,l,m-l,K,r-l-1,1);
 fixed(m,r,a,b,K,t);
}

vec cube_series(int n){
    vec f(n),k(n),g(n);f[0]=1;
    FF(0,n,f,g,k);
    vec K=con(f.data(),n,k.data(),n);K.resize(n);
    return K;
}
vec section(const vec& K,int t){
    int n=int(K.size());
    vec a=K,b(n+1);a.insert(a.begin(),0);fixed(0,n+1,a,b,K,t);
    vec y;
    for(int i=0;i<=n;i+=p)y.push_back(a[i]);
    return y;
}
void verify_equation(const Poly& P,const vec& y){
    assert(P[0][0]==0 && P[0][1]);
    int bound=(p+2)*(p+3)*(6*(P.h-1)+16*(P.d-1))/12;
    assert(int(y.size())>bound);
    int n=bound+1;
    vec v(n);
    for(int j=P.d-1;j>=0;--j){
        if(j<P.d-1){v=con(v.data(),n,y.data(),n);v.resize(n);}
        for(int i=0;i<P.h;i++)v[i]=mod(v[i]+P[i][j]);
    }
    for(int x:v)assert(x==0);
    cout<<"equation checked through "<<bound<<endl;
}
Poly product(const Poly& A,const Poly& B){
    int h=A.h+B.h-1,d=A.d+B.d-1;
    assert(1LL*min(A.h,B.h)*min(A.d,B.d)*(p-1)*(p-1)<(1LL<<32));
    auto pack=[&](const Poly& X){
        vec a(X.h*d);
        for(int i=0;i<X.h;i++)copy(X[i].begin(),X[i].end(),a.begin()+d*i);
        mpz_class z;
        mpz_import(z.get_mpz_t(),a.size(),-1,4,0,0,a.data());
        return z;
    };
    mpz_class z=pack(A)*pack(B);
    assert(mpz_sizeinbase(z.get_mpz_t(),2)<=32ULL*h*d);
    vector<uint32_t> a(h*d);
    mpz_export(a.data(),nullptr,-1,4,0,0,z.get_mpz_t());
    Poly C(h,d);
    for(int i=0;i<h;i++)for(int j=0;j<d;j++)C[i][j]=a[i*d+j]%p;
    return C;
}
Poly ppower(const Poly& P,int k){
    if(k==1)return P;
    if(k%2)return product(ppower(P,k-1),P);
    Poly A=ppower(P,k/2);
    return product(A,A);
}
Poly next_state(const Poly& A,const Poly& power){
    assert(1LL*A.h*A.d*(p-1)*(p-1)<(1LL<<31));
    Poly B(A.h,A.d);
    for(int u=0;u<B.h;u++)for(int v=0;v<B.d;v++){
        int sum=0;
        int h0=max(0,p*u-power.h+1),h1=min(A.h,p*u+1);
        int d0=max(0,p*v-power.d+1),d1=min(A.d,p*v+1);
        for(int i=h0;i<h1;i++){
            const int* x=A[i].data();
            const int* y=power[p*u-i].data();
            int sub=0;
            for(int j=d0;j<d1;j++)sub+=x[j]*y[p*v-j];
            sum+=sub;
        }
        B[u][v]=sum%p;
    }
    assert(!B[0][0]);
    return B;
}
void test_states(const Poly& P,const Row& recur,int period,int width){
    int d=int(recur.size())-1;
    assert(d>0&&recur.back()==1);
    Poly A(P.h,P.d+1),check=A;
    for(int i=0;i<P.h;i++)for(int j=1;j<P.d;j++)A[i][j+1]=mod(j*P[i][j]);
    Poly power=ppower(P,p-1);
    vector<Row> z;
    for(int i=0;i<=d;i++){
        check=add(check,A,recur[i]);
        z.push_back(diagonal(A,P,width));
        if(i<d)A=next_state(A,power);
    }
    for(auto& r:check.a)for(int x:r)assert(!x);
    while(int(z.size())<period+d+3){
        int ix=int(z.size())-d;
        Row y(width);
        for(int i=0;i<d;i++)for(int j=0;j<width;j++)y[j]-=recur[i]*z[ix+i][j];
        for(int& x:y)x=mod(x);
        z.push_back(y);
    }
    for(int i=0;i+1<int(z.size());i++)
        for(int j=0;j<width;j++)z[i][j]=mod(z[i+1][j]-z[i][j]);
    z.pop_back();
    assert(z[0][0]&&z[1][0]);
    // Echelon basis of the span of period differences starting at n=3.
    vector<Row> basis(width);
    auto reduce=[&](Row a){
        for(int i=0;i<width;i++)if(a[i]){
            if(basis[i].empty())break;
            int c=a[i];
            for(int j=i;j<width;j++)a[j]=mod(a[j]-c*basis[i][j]);
        }
        return a;
    };
    int rank=0;
    for(int i=2;i<2+d;i++){
        Row x(width);
        for(int j=0;j<width;j++)x[j]=mod(z[i+period][j]-z[i][j]);
        x=reduce(x);
        for(int j=0;j<width;j++)if(x[j]){
            int f=inv(x[j]);
            for(int& a:x)a=mod(a*f);
            basis[j]=x;rank++;break;
        }
    }
    Row counts(width);
    for(int i=2;i<2+period;i++){
        Row y=reduce(z[i]);
        for(int j=0;j<width&&!y[j];j++)counts[j]++;
    }
    cout<<"recurrence degree "<<d<<", starting differences "<<z[0][0]<<" "<<z[1][0]<<endl;
    cout<<"stride "<<period<<", rank "<<rank<<", projected phases containing zero:";
    for(int x:counts)cout<<" "<<x;
    cout<<endl;
    assert(counts.back()==0);
}
int main(){
    static_assert(sizeof(int)==4);
    p=23;
    int size=(p+2)*(p+3)*(6*79+16*93)/12;
    auto K=cube_series(p*size);
    for(int t:{0,-1}){
        ifstream f("section"+to_string(p)+"t"+to_string(-t)+".txt");
        int h,d,n;
        f>>h>>d>>n;
        assert(f && h==(t==0?79:80) && d==94 && n==(t==0?38:45));
        Row b(n+1);
        for(int& x:b){f>>x;assert(f&&x>=0&&x<p);}
        Poly P(h,d);
        for(Row& row:P.a)for(int& x:row){f>>x;assert(f&&x>=0&&x<p);}
        string junk;assert(!(f>>junk));
        cout<<"p="<<p<<", t="<<t<<endl;
        verify_equation(P,section(K,t));
        test_states(P,b,t==0?2640:528,t==0?15:17);
    }
}
