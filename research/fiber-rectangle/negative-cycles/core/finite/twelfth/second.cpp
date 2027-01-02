// Second discrepancies for parity-restricted nonstructural residues, C++17.
#include <cassert>
#include <vector>
#include <iostream>
#include <cstdlib>
using namespace std;
using V = vector<int>;
using ll=long long;
int p;
int mod(ll a){int b=a%p;return b<0?b+p:b;}
int dot(const V&x,const V&y,int j){
    ll s=0;
    for(int i=1;i<j;++i)s+=ll(x[i])*y[j-i];
    return mod(s);
}
void test(int prime,int r){
    p=prime;
    assert(p>=11 && p<=10000 && r>0 && r<=p-2);
    int n=2*p;
    V f(n),sq(n),h(n),K(n+1),u(n+1),v(n+1),w(n+1),g(n+1);
    int a=mod(2LL*r*r*(r+1));
    for(int i=0;i<n;++i){
        if(!i)f[i]=1;
        else if(i==1)f[i]=h[0];
        else f[i]=mod(dot(f,h,i-1)+h[i-1]+f[i-1]*h[0]);
        sq[i]=i?mod(dot(f,f,i)+2*f[i]):1;
        h[i]=mod(-mod(1LL*(i+2)*(2*i+1))*ll(sq[i])*((p+1)/2));
        K[i+1]=i?mod(dot(sq,f,i)+sq[i]+f[i]):1;
    }
    for(int j=1;j<=n;++j){
        u[j]=mod(K[j]+dot(K,g,j));
        v[j]=mod(1LL*j*u[j]+1LL*a*dot(u,u,j));
        w[j]=mod(1LL*j*v[j]+1LL*a*dot(u,v,j));
        g[j]=mod(-2LL*((3LL*r*r+2*r)*u[j]-(3*r+1)*v[j]+w[j]));
    }
    int d1=mod(u[p]-u[1]),d2=mod(u[n]-u[2]);
    cout<<p<<" "<<r<<" "<<u[1]<<" "<<u[p]<<" "<<u[2]<<" "<<u[n]<<" "<<d1<<" "<<d2<<endl;
}
int main(){
    int q,r;
    while(cin>>q>>r)test(q,r);
}
