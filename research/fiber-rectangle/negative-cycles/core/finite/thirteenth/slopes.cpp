// Top coefficients of the reduced interpolation polynomials, C++17.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <cassert>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
using I=long long;
using V=vector<int>;
int p;
int red(I x){x%=p;return int(x<0?x+p:x);}
int power(int a,int n){
    int b=1;
    while(n){
        if(n%2)b=red(I(a)*b);
        a=red(I(a)*a);n/=2;
    }
    return b;
}
int dot(const V &x,const V &y,int n){
    I v=0;
    for(int i=1;i<n;i++)v+=I(x[i])*y[n-i];
    return red(v);
}
void test(int r,int k,int d){
    int n=(k+1)*p;
    assert(11<=p&&p<=32000&&1<=r&&r<=p-2&&2<=k&&k<=3);
    V W(n+2),S(n+2),V0(n+1),K(n+1),u(n+1),v(n+1),g(n+1),U(p+1),B(p+1),G(p+1);
    int f=red(2LL*r*r*(r+1)),df=red(6LL*r*r+4*r),A=red(3LL*r*r+2*r);
    W[1]=1;
    // V0 initially stores (1-2i)*[x^i]WW'.
    for(int i=1;i<=n;++i){
        if(i>1)W[i]=dot(W,V0,i);
        S[i+1]=dot(W,W,i+1);
        V0[i]=red(I(1-2*i)*(i+1)*S[i+1]%p*((p+1)/2));
        K[i]=dot(S,W,i+2);
    }
    for(int i=1;i<=n;++i){
        u[i]=red(K[i]+dot(K,g,i));
        int uu=dot(u,u,i);
        v[i]=red(I(i)*u[i]+I(f)*uu);
        int uv=dot(u,v,i);
        int w=red(I(i)*v[i]+I(f)*uv);
        g[i]=red(-2*(I(A)*u[i]-I(3*r+1)*v[i]+w));
        if(i<=p){
            U[i]=dot(K,G,i);
            B[i]=red(I(i)*U[i]+I(df)*uu+2LL*f*dot(u,U,i));
            int dw=red(I(i)*B[i]+I(df)*uv+I(f)*(dot(U,v,i)+dot(u,B,i)));
            G[i]=red(-2*(I(A)*U[i]+I(6*r+2)*u[i]-3LL*v[i]-I(3*r+1)*B[i]+dw));
        }
    }
    for(int j=1;j<k;++j)assert(red(u[j*p]-u[j])==0);
    assert(red(u[k*p]-u[k])==d&&d!=0);
    int next=red(u[(k+1)*p]-u[k+1]);
    int deriv=red(I(df)*u[p]+I(f)*U[p]);
    int lambda=red(I(k)*deriv+I(k)*next*power((k+1)*d,p-2));
    // Compute the seed as [x^r] beta z. All denominators here are units.
    for(int i=1;i<=r;++i)V0[i]=red(I(i+1)*S[i+1]*((p+1)/2));
    V Z(r+1);Z[0]=1;int seed=0;
    for(int i=1;i<=r;++i){
        if(i>1){
            int j=i-1;
            Z[j]=red(red(2LL*(r-j)*(r-j)*(r-j+1))*I(power(j,p-2))%p*red(K[j]+dot(K,Z,j)));
        }
        I beta=-I((p+1)/2)*dot(V0,V0,r+2-i);
        for(int j=1;j<=r+1-i;++j)beta+=I(j)*V0[j]*S[r+3-i-j];
        seed=red(seed+I(red(beta))*Z[i-1]);
    }
    cout<<p<<" "<<r<<" "<<k<<" "<<d<<" "<<next<<" "<<deriv<<" "<<lambda<<" "<<seed<<"\n";
}
int main(){
    cout<<"p r k delta_k delta_next Np_derivative Lambda seed\n";
    string k;int r,v,d;
    while(cin>>p>>r>>k>>v>>d){
        if(k=="inf")continue;
        test(r,stoi(k),d);
    }
}
