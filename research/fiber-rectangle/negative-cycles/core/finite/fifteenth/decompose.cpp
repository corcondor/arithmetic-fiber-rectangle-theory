// Exact CM remainder and correction at two exponents, using the original ODE.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=long long;
using V=vector<int>;
const int d=242;
int p;
int red(I a){return (a%p+p)%p;}
I dot(const V& a,const V& b,int k,int i,int end){
    I s=0;
    for(;i<end;++i)s+=I(a[i])*b[k-i];
    return s;
}
V moments(int r,int n){
    V w(n+1),v(n+1),sq(n+2),K(n+1);
    w[1]=1;
    for(int j=1;j<=n;j++){
        if(j>1){
            I s=0;
            for(int i=1;i<j;i++)s+=w[j-i]*I(red(I(1-2*i)*v[i]));
            w[j]=red(s);
        }
        I s=0;
        for(int i=1;i<=j;i++)s+=I(w[i])*w[j+1-i];
        sq[j+1]=red(s);
        v[j]=red(red(s)*I(j+1)*((p+1)/2));
    }
    for(int j=1;j<=n;++j)K[j]=red(dot(w,sq,j+2,1,j+1));
    V u(n+1),x(n+1),y(n+1),g(n+1);g[0]=1;
    I f=2*r*r*(r+1);
    for(int j=1;j<=n;++j){
        u[j]=red(dot(K,g,j,1,j+1));
        x[j]=red(I(j)*u[j]+f*dot(u,u,j,1,j));
        y[j]=red(I(j)*x[j]+f*dot(u,x,j,1,j));
        g[j]=red(-2*(3*r*r+2*r)*I(u[j])+2*(3*r+1)*I(x[j])-2LL*y[j]);
    }
    return u;
}
int main(){
    int r;
    while(cin>>p>>r){
        assert(p>=5&&p<=33000&&1<=r&&r<=3);
        V H(d+1);
        for(auto& a:H){cin>>a;assert(cin&&a>=0&&a<p);}
        assert(H[d]==1);
        V u=moments(r,2*p);
        V D(2*p+1);
        for(int i=0;i+d<=2*p;++i){
            I s=0;
            for(int j=0;j<=d;++j)s+=I(H[j])*u[i+j];
            D[i]=red(s);
        }
        for(int i:{1,2}){
            V R(max(d+1,i*p+1));
            R[i*p]=1;R[i]=-1;
            I corr=0;
            for(int k=i*p;k>=d;--k){
                int q=R[k];
                corr+=I(q)*D[k-d];
                for(int j=0;j<=d;++j)R[k-d+j]=red(R[k-d+j]-I(q)*H[j]);
                assert(!R[k]);
            }
            I rem=0;
            for(int j=0;j<=min(d-1,2*p);j++)rem+=I(u[j])*R[j];
            int delta=red(u[i*p]-u[i]);
            assert(delta==red(rem+corr));
            cout<<p<<" "<<r<<" "<<i<<" "<<red(rem)<<" "<<red(corr)<<" "<<delta<<endl;
        }
    }
}

