// Local values, slopes in index and ODE parameter. Independent p^2 path calculation.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <sstream>
#include <string>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=long long;
using V=vector<int>;
struct Ring {
 int p,M;
 int red(I x) const {x%=M;return int(x>M/2?x-M:x<-M/2?x+M:x);}
 int pos(I x) const {return (x%p+p)%p;}
 int inv(int a) const {
    I x=1,t=a;
    for(int i=M-p-1;i;i>>=1,t=red(t*t))if(i&1)x=red(x*t);
    assert(red(x*a)==1);return x;
 }
 // kernel is in descending order, so consecutive terms have unit stride.
 int dot(const int* a,const int* b,int n)const{
    I u=0;
    for(int h=0;h<n;h+=2048){
       I v=0;
       int stop=min(h+2048,n);
       #pragma omp simd reduction(+:v)
       for(int i=h;i<stop;++i)v+=I(a[i])*b[i];
       u+=v%M;
    }
    return red(u);
 }
 int f(int i) const {return red(2LL*i*i*(i+1));}
};
struct Group:Ring {
 V U,W,F,T,v,dv,K,H,beta,den;
 int n;
 void init(){
    assert(11<=p&&p<=10000);
    M=p*p;
    n=max(W.empty()?2*p:3*p,max(U.empty()?0:U.back(),W.empty()?0:W.back())+p);
    assert(n<=30000);
    F=T=v=dv=V(n);
    K=H=beta=den=V(n+1);
    V rF(n),rT(n),rv(n),rd(n);
    I half=(M+1)/2;
    for(int j=0;j<n;j++){
       const int i=n-1-j;
       rF[i]=F[j]=j?dot(F.data(),H.data()+i+1,j):1;
       rT[i]=T[j]=dot(F.data(),rF.data()+i,j+1);
       rv[i]=v[j]=red(red(I(j+2)*T[j])*half);
       rd[i]=dv[j]=red(I(j+1)*v[j]);
       H[i]=red(-I(2*j+1)*v[j]);
       K[i]=dot(F.data(),rT.data()+i,j+1);
       if(j<2*p)beta[j+1]=red(dot(T.data(),rd.data()+i,j+1)-half*dot(v.data(),rv.data()+i,j+1));
       if(j%p)den[j]=inv(j);
    }
 }
 // Paths with no intermediate multiple of p. Starting at offset base.
 struct Row{int C,B,A,D,E,dC,dA;};
 Row row(int m,int r,int base,int len,bool deriv){
    const int top=max(len*p,r+(len>=2?p:0));
    V z(top+1),u(p+1);
    z[0]=1;
    Row R{};
    for(int j=1;j<=top;++j) {
        const int a=dot(z.data(),K.data()+n-j,j);
        int da=0;
        if(deriv&&j<=p){
           // d z_j/dt=(j-1)z_j+u_j. For i=0, set u_0=0 and treat separately.
           // i>=1 contributes an extra -z_i inside the convolution.
           da=red(I(j-1)*a+dot(u.data(),K.data()+n-j,j)-a+K[n-j]);
        }
        I fac=f(m-base-j);
        if(j%p){
           int d=red(fac*den[j+base]);
           z[j]=red(I(d)*a);
           if(deriv&&j<=p)u[j]=red(I(d)*red(da-I(j-1)*a));
        } else {
           int c=red(fac*a);
           if(j==p){R.A=c;R.dA=red(fac*da);}
           if(j==2*p)R.D=c;
           if(j==3*p)R.E=c;
        }
    }
    for(int i=0;i<r;i++){
       R.C=red(R.C+I(z[i])*beta[r-i]);
       if(deriv){
          int a=red(I(i-1)*z[i]+u[i]);
          if(i==0)a=0;
          R.dC=red(R.dC+I(red(a+I(r-i-1)*z[i]))*beta[r-i]);
       }
    }
    if(len>=2) for(int i=0;i<p+r;i++)R.B=red(R.B+I(z[i])*beta[p+r-i]);
    return R;
 }
 string solve(){
    init();ostringstream out;
    for(int r:U) {
       if(find(W.begin(),W.end(),r)!=W.end())continue;
       auto x=row(r,r,0,0,true),y=row(r+p,r,0,2,false);
       auto z=row(r+p,r,p,0,false);
       assert(x.C%p==0&&y.A%p);
       int f1=red(z.C+I(p)*red(I(y.B)*inv(y.A)));
       assert(f1%p==0);
       out<<p<<" "<<r<<" 1 "<<pos(x.C/p)<<" "<<pos((f1-x.C)/p)<<" "<<pos(x.dC)<<"\n";
    }
    for(int r:W) {
       auto a=row(r+p,r,0,2,true);
       assert(a.A%p==0);
       if(a.D%p==0 || !pos(a.C)) {
          out<<p<<" "<<r<<" 0 "<<pos(a.C)<<" "<<pos(a.D)<<" "<<pos(a.dA)<<"\n";
          continue;
       }
       int sigma=red(I(a.D)*inv(2));
       int f0=pos(a.B+I(a.C)*(a.A/p));
       auto b=row(r+3*p,r,0,3,false);
       auto c=row(r+3*p,r,2*p,1,false);
       assert(c.A%p==0&&b.A%p==0);
       int pz3=red(I(inv(3))*red(b.E+I(b.D)*(b.A/p)+I(sigma)*(c.A/p)));
       int f1=pos(b.B+I(b.C)*red(I(pz3)*inv(sigma)));
       out<<p<<" "<<r<<" 2 "<<f0<<" "<<pos(f1-f0)<<" "<<pos(I(a.C)*a.dA)<<"\n";
    }
    return out.str();
 }
};
int main(){
    vector<Group> all;int p,a,b;
    while(cin>>p>>a>>b){
       Group g;g.p=p;
       g.U.resize(a);g.W.resize(b);
       for(int &i:g.U)cin>>i;
       for(int &i:g.W)cin>>i;
       all.push_back(g);
    }
    vector<string> lines(all.size());
    #pragma omp parallel for schedule(dynamic)
    for(int i=int(all.size())-1;i>=0;i--)lines[i]=all[i].solve();
    for(auto &s:lines)cout<<s;
}
