// Exact finite part of the two-weight theorem.  g++ -O3 -std=c++17 box.cpp -o box
#include <cstdint>
#include <iostream>
#include <array>
#include <stdexcept>
using N=std::uint64_t;
constexpr unsigned M=16, ell=5;
static_assert((1U<<(ell-1))<2*M && 2*M<=(1U<<ell));
constexpr N P=1000000007;
constexpr unsigned D=32*M*ell, gap=8*M*ell;
using Vec=std::array<N,M+1>;
constexpr N add(N x,N y){return (x+y)%P;}
constexpr N mul(N x,N y){return (x*y)%P;}
constexpr N sub(N x,N y){return (x+P-y)%P;}
N bin[M+1][M+1];
struct Pair{N u,v;};
Pair terms[M][M][M];
int main(){
  for(unsigned r=0;r<=M;++r) {
    bin[r][0]=bin[r][r]=1;
    for(unsigned j=1;j<r;++j) bin[r][j]=bin[r-1][j]+bin[r-1][j-1];
  }
  // Powers t^e for the entire rectangle, including the auxiliary diagonal.
  static Vec pw[(D+gap)/2+1];
  pw[0].fill(1);
  for(unsigned k=1;k<=(D+gap)/2;++k)
    for(unsigned i=1;i<=M;++i)pw[k][i]=mul(pw[k-1][i],i*i);
  N counts[M+1]={}, checksum[M+1]={}, tested=0, undecided=0;
  for(unsigned d=2;d<D;d+=2){
    const auto &x=pw[d/2]; const N s=d+2;
    Vec g{};g[1]=1;
    for(unsigned t=2;t<=M;++t){
      for(unsigned i=1;i<t;++i){
        unsigned l=t-i;
        N u=mul(2*bin[t-2][i-1],mul(x[i],sub(2*l,s*i)));
        g[t]=add(g[t],mul(u,mul(g[i],g[l])));
      }
    }
    for(unsigned r=1;r<M;++r)for(unsigned p=0;p<M-r;++p){
      unsigned t=r+p+1;
      for(unsigned j=0;j<=p;++j){
        unsigned i=r+j,l=p-j+1;
        N factor=mul(2*bin[p][j],g[l]);
        terms[r][p][j]={mul(factor,sub(mul(s*i,x[t]),mul(2*i,x[l]))),
                         mul(factor,mul(l,sub(x[t],x[l])))};
      }
    }
    for(unsigned e=2;e<d+gap;e+=2){
      if(e==d)continue;
      ++tested;
      Vec h{},w{};
      for(unsigned k=0;k<M;++k)h[k]=mul(g[k+1],pw[e/2][k+1]);
      N z=sub(e,s);
      for(unsigned r=1;r<M;++r){
        for(unsigned p=0;p<M-r;++p){
          N v=h[p+1];
          for(unsigned j=0;j<=p;++j){
            Pair c=terms[r][p][j];
            v=add(v,mul(add(c.u,mul(z,c.v)),h[j]));
          }
          w[p]=v;
        }
        h.swap(w);
        unsigned m=r+1;
        if(h[0]==0){std::cout<<"UNDECIDED "<<d<<" "<<e<<" "<<m<<"\n";++undecided;}
        checksum[m]=add(mul(257,checksum[m]),h[0]);++counts[m];
        if(d==2 && e==4 && ((m==2 && h[0]!=P-36)||(m==3 && h[0]!=1728)))
            throw std::logic_error("base cases");
      }
    }
  }
  if(tested!=N(D/2-1)*(D/4+gap/2-2))throw std::logic_error("pair count");
  for(unsigned m=2;m<=M;++m)std::cout<<m<<" "<<counts[m]<<" "<<checksum[m]<<"\n";
  std::cout<<"modulus "<<P<<", distinct-weight pairs "<<tested<<", zero residues "<<undecided<<"\n";
  return undecided!=0;
}