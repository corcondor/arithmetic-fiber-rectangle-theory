// Compute the first nonintegral coefficient of t(x)/x at each tested prime.
// c++ -O3 -std=c++17 -march=native uniformizer.cpp -o uniformizer
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <cstdlib>
#include <algorithm>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using I=std::int64_t;
using V=std::vector<int>;
int mod(I n,int p){return (n%p+p)%p;}
bool prime(int p){for(int i=2;i*i<=p;++i)if(p%i==0)return false;return p>=2;}
I dot(const int* a,const int* b,int n){
  I v=0;
  for(int i=0;i<n;++i)v+=a[i]*b[i];
  return v;
}
struct Series {
  int p,b;
  V f,g,h;
  Series(int prime):p(prime),b(2*p),f(b+1),g(b+1),h(b+1){
    f[0]=1; g[b]=1; h[0]=1;
  }
  void extend(int first,int last){
    // f=W/x, h=x/W, g the reversed copy of f.
    if(first==1)h[1]=1;
    for(int n=first;n<last;++n){
      I a=dot(g.data()+b-n+1,h.data()+1,n);
      f[n]=mod(-a,p);
      g[b-n]=f[n];
      I z=dot(f.data(),g.data()+b-n,n+1)%p;
      h[n+1]=mod((n+2)*I(2*n+1)*z*((p+1)/2),p);
    }
  }
};
// Independent evaluation of g_{2p+1} modulo p^2 at an exceptional prime.
// Use Pascal's triangle to avoid any division.
int direct(int p){
  int M=p*p;
  V g(2*p+2),row(2*p+1);
  g[1]=row[0]=1;
  for(int n=2;n<=2*p+1;++n){
    I sum=0;
    for(int i=1;i<n;++i){
      I j=n-i;
      I factor=(i*j+2*(i-j)*(i-j))%M;
      I t=(I(row[i-1])*g[i])%M;
      sum+=((t*g[j])%M)*factor%M;
    }
    g[n]=mod(-2*n*(sum%M),M);
    if(n<=2*p)
      for(int i=n-1;i>=1;--i){
        row[i]+=row[i-1];
        if(row[i]>=M)row[i]-=M;
      }
  }
  assert(g[p+1]%p==0 && g[2*p+1]%p==0);
  return g[2*p+1]/p;
}
int main(int argc,char**argv){
  int lim=argc>1?std::atoi(argv[1]):10000;
  assert(5<=lim&&lim<=25000);
  for(int p=5;p<=lim;++p)if(prime(p)){
    Series A(p);A.extend(1,p);
    assert(A.h[2]==mod(-9,p));
    int gamma=mod(4*(A.h[p]-1),p);
    int k=1;
    if(gamma==0){k=2;A.extend(p,2*p);}
    int delta=mod(A.h[k*p]-A.h[k],p);
    assert(delta!=0);
    int residue=mod(k==1?delta:delta*((p+1)/2),p);
    if(k==2)assert(direct(p)==mod(-16*delta,p));
    std::cout<<p<<" "<<gamma<<" "<<k<<" "<<A.h[k*p]<<" "<<delta<<" "<<residue<<"\n";
  }
}
