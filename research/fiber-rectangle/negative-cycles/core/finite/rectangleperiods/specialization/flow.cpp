// Independent row order. Compute the power series X, F by the Euler-operator
// recurrence (1) in the paper. No divided-power / interval coefficients.
#include <cstdio>
#include <cstdint>
#include <cassert>
using I=std::int64_t;
constexpr int M=16;
using V=I[M+1];
template<I mod> void run(){
  auto reduce=[](I x)->I {return (x%mod+mod)%mod;};
  V x{},D{},E{},inv{},hash{},f{},a0[M+1]{},a1[M+1]{};
  inv[1]=1; for(int j=2;j<=M;++j)inv[j]=mod-(mod/j)*inv[mod%j]%mod;
  for(int j=1;j<=M;++j){assert(j*inv[j]%mod==1);D[j]=1;}
  int count=0,nzero=0;
  for(int d=2;d<2560;d+=2){
    int s=d+2;
    for(int j=1;j<=M;++j){D[j]=D[j]*j*j%mod;E[j]=1;}
    x[1]=1;
    for(int t=2;t<=M;++t){
      I y=0;
      for(int i=1;i<t;++i){
        int l=t-i;
        y+=(D[i]*(4*l-2*s*i)%mod)*(x[i]*x[l]%mod)%mod;
      }
      x[t]=reduce(y)*inv[t-1]%mod;
      for(int i=1;i<t;++i){
        int l=t-i;
        a0[t][i]=reduce(x[l]*reduce(2*s*i*D[t]-4*i*D[l]));
        a1[t][i]=reduce(x[l]*reduce(2*l*(D[t]-D[l])));
      }
    }
    for(int e=2;e<d+640;e+=2){
      for(int j=1;j<=M;++j){E[j]=E[j]*j*j%mod;f[j]=E[j]*x[j]%mod;}
      if(e==d)continue;
      ++count;
      for(int r=1;r<M;++r){
        for(int t=M;t>r;--t){
          I y=(t-r)*f[t];
          for(int i=r;i<t;++i)
            y+=((a0[t][i]+(e-s)*a1[t][i])%mod)*f[i]%mod;
          f[t]=reduce(y);
        }
        hash[r+1]=(hash[r+1]*257+f[r+1])%mod;
        if(!f[r+1]){std::printf("zero residue %d %d %d\n",d,e,r+1);++nzero;}
      }
    }
  }
  for(int j=2;j<=M;++j)std::printf("%d %d %lld\n",j,count,(long long)hash[j]);
  std::printf("modulus %lld, distinct-weight pairs %d, zero residues %d\n",(long long)mod,count,nzero);
  assert(count==1225282 && !nzero);
}
int main(){run<1000000007>();run<998244353>();}
