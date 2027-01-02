// Independent forward certificate over F_p. No adjoint recurrence.
// Compile as C++17, assertions enabled. Reads no data files.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

constexpr int L = 1024, N = 146;
constexpr int primes[] = {5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73};
using Mask = std::bitset<L+1>;

int power(int x, int e, int p) {
    int v=1;
    for (; e; e>>=1,x=x*x%p) if(e&1) v=v*x%p;
    return v;
}

struct Sieve {
    int p, period, aa=-1, C=0;
    int B[N+1][N+1]{}, f[N+1]{}, g[N+1]{};
    Mask positions[N+1]{};
    std::vector<Mask> masks;
    std::vector<unsigned char> made;
    std::uint64_t before=0, after=0;
    explicit Sieve(int prime):p(prime),period(p*(p-1)/2),masks(period),made(period) {
        for(int l=2;l*l<=p;l++)assert(p%l!=0);
        assert(2*p<=N);
        for(int n=0;n<=2*p;n++){
            B[n][0]=B[n][n]=1;
            for(int j=1;j<n;j++) B[n][j]=(B[n-1][j-1]+B[n-1][j])%p;
        }
        for(int m=1;m<=L;m++){
            int n=m;
            while(n>2*p)n-=p;
            positions[n].set(m);
        }
    }
    void outer(int a){
        aa=a;
        C=(a+1)%p;
        std::fill(made.begin(),made.end(),0);
        for(int i=1;i<=2*p;i++)f[i]=power(i,2*a,p);
        g[1]=1;
        for(int n=2;n<=2*p;n++){
            std::int64_t t=0;
            for(int i=1;i<n;i++)
                t+=std::int64_t(B[n-2][i-1])*f[i]*(n-i-C*i)*g[i]*g[n-i];
            g[n]=(t%p+p)%p;
        }
    }
    Mask zeros(int a,int b){
        if(aa!=a)outer(a);
        const int key=b%period;
        if(made[key])return masks[key];
        made[key]=1;
        // The letters a,b here are half exponents. This recurrence
        // gives F_r = L_r / 4^(r-1), with normalized g as well.
        int E=(b-a-1)%p;
        int W[N+1][N+1], h[N+1];
        for(int n=1;n<=2*p;n++){
            h[n]=power(n,2*b,p)*g[n]%p;
            for(int i=1;i<n;i++){
                int j=n-i;
                int w=((C*i+E*j)*f[n]-(i+E*j)*f[j])%p;
                W[n][i]=w*g[j]%p;
            }
        }
        auto &mask=masks[key];
        mask.reset();
        for(int r=1;r<=2*p;r++){
            if(h[r]==0)mask|=positions[r];
            for(int n=2*p;n>r;n--){
                int t=h[n];
                auto first=B[n-r-1];
                auto second=W[n]+r;
                auto third=h+r;
                for(int j=0;j<n-r;j++) t+=first[j]*second[j]*third[j];
                h[n]=t%p;
            }
        }
        return mask;
    }
};

int main(){
    std::vector<Sieve> tests;
    tests.reserve(std::size(primes));
    for(int p:primes)tests.emplace_back(p);
    std::vector<Mask> from(L+2);
    for(int m=L;m>=1;m--){from[m]=from[m+1];from[m].set(m);}
    std::uint64_t count=0,unresolved=0;
    for(int a=1;2*a<L;a++){
        for(int b=1;b<6*L+a;b++){
            if(a==b)continue;
            int start=2*a+1;
            if(b>a)start=std::max(start,(b-a)/6+1);
            Mask todo=from[start];
            std::size_t alive=todo.count();
            count+=alive;
            for(auto &test:tests){
                if(!alive)break;
                test.before+=alive;
                todo&=test.zeros(a,b);
                alive=todo.count();
                test.after+=alive;
                if(test.p==71 && alive){
                    for(int m=start;m<=L;m++)if(todo[m])
                        std::cout<<"to 73: a="<<2*a+1<<" b="<<2*b+1<<" m="<<m<<'\n';
                }
            }
            unresolved+=alive;
        }
        if(a%32==0)std::cerr<<"outer exponent "<<2*a<<std::endl;
    }
    std::cout<<"tested "<<count<<'\n';
    for(auto const &test:tests)
        std::cout<<test.p<<" "<<test.before-test.after<<" "<<test.after<<'\n';
    std::cout<<"unresolved "<<unresolved<<'\n';
    return unresolved!=0;
}
