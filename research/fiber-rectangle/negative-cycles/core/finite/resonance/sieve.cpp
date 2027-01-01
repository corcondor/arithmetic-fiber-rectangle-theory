// Exact equal-weight certificate. Compile as C++17 with assertions enabled.
// Yuta Shibahara (corcondor) x AI. See finite.md for the two recurrences.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using std::vector;

constexpr int depth = 1024;
constexpr int small[] = {5,7,11,13,17,19};
constexpr int extra[] = {23,29,31,37,41,43,47,53,59,61,67,71,73,79};
using Count = std::uint64_t;

struct Prime {
    int p,n,period;
    vector<vector<int>> bin, powers, g;
    Prime(int P, int N) : p(P),n(N),period(p*(p-1)/2),
        bin(n+1,vector<int>(n+1)), powers(depth/2+1,vector<int>(n+1)),
        g(depth/2+1,vector<int>(n+1)){
        for(int i=2;i*i<=p;++i) assert(p%i);
        assert(p>=5 && p<=127 && n<=2*p);
        bin[0][0]=1;
        for(int i=1;i<=n;++i) {
            bin[i][0]=1;
            for(int j=1;j<=i;++j)bin[i][j]=(bin[i-1][j-1]+bin[i-1][j])%p;
            powers[0][i]=1;
            for(int a=1;2*a<=depth;++a)
                powers[a][i]=powers[a-1][i]*i%p*i%p;
        }
        for(int a=1;2*a<=depth;++a){
            int s=(2*a+2)%p;
            auto &G=g[a];
            G[1]=1;
            for(int M=2;M<=n;++M){
                std::int64_t value=0;
                for(int i=1;i<M;++i){
                    int l=M-i;
                    value+=2LL*bin[M-2][i-1]*powers[a][i]*(2*l-s*i)*G[i]*G[l];
                }
                G[M]=(value%p+p)%p;
            }
        }
    }
    int pow_e(int x, int b) const{
        return powers[(b-1)%((p-1)/2)+1][x];
    }
    // Last row of the spectral projection with denominators cleared.
    // All products here are integer formulas. No division mod p.
    int value(int a, int b, int m) const{
        assert(m>=1 && m<=n);
        const int s=(2*a+2)%p,t=(2*b-2*a-2)%p;
        auto &D=powers[a];
        auto &G=g[a];
        int y[255];
        y[m]=1;
        std::int64_t output=0;
        for(int i=m;i>=1;--i){
            if(i<m){
                std::int64_t z=0;
                for(int l=1;i+l<=m;++l){
                    int w=2*((s*i+t*l)*D[i+l]-(2*i+t*l)*D[l])%p;
                    z+=(std::int64_t)y[i+l]*bin[m-i-1][l-1]*G[l]*w;
                }
                y[i]=z%p;
            }
            output+=(std::int64_t)y[i]*pow_e(i,b)*G[i]*bin[m-1][i-1];
        }
        return (output%p+p)%p;
    }
    int reduce(int m) const { return m<=p?m:p+1+(m-1)%p; }
};

struct Table : Prime{
    vector<unsigned char> marks;
    int stride;
    Table(int P):Prime(P,2*P), marks(period*period*(n+1)),stride(n+1){
        assert(period<=depth/2);
        for(int a=1;a<=period;++a)for(int b=1;b<=period;++b){
            int s=(2*a+2)%p,t=(2*b-2*a-2)%p;
            auto &D=powers[a];
            auto &G=g[a];
            int h[40],w[40][40];
            assert(n<40);
            for(int M=1;M<=n;++M){
                h[M]=G[M]*pow_e(M,b)%p;
                for(int i=1;i<M;++i){
                    int l=M-i;
                    w[M][i]=2*((s*i+t*l)*D[M]-(2*i+t*l)*D[l])%p*G[l]%p;
                }
            }
            // Independently check every small-prime entry using the
            // adjoint when CHECK_ALL is defined, otherwise sample it.
            auto row=&marks[((a-1)*period+(b-1))*stride];
            for(int r=1;r<=n;++r){
                row[r]=(h[r]+p)%p;
#ifndef CHECK_ALL
                if((17*a+13*b+r)%101==0)
#endif
                    assert(row[r]==value(a,b,r));
                for(int M=n;M>r;--M){
                    int z=h[M];
                    for(int i=r;i<M;++i)
                        z+=bin[M-r-1][i-r]*w[M][i]*h[i];
                    h[M]=z%p;
                }
            }
        }
    }
    const unsigned char* at(int a,int b)const{
        return &marks[(((a-1)%period)*period+(b-1)%period)*stride];
    }
};
struct Triple{int a,b,m;};
int main(){
    std::ios::sync_with_stdio(false);
    vector<Table> tables;
    tables.reserve(std::size(small));
    for(int p:small)tables.emplace_back(p);
    Count checked=0, outer=0, multiple=0;
    Count used[std::size(small)]={};
    std::array<Count,depth+1> count{};
    vector<Triple> rest;
    const unsigned char *r[std::size(small)];
    // Here a and b in the code are d/2 and e/2.
    for(int a=1;2*a<depth;++a){
        for(int b=1;b<a+6*depth;++b){
            if(a==b)continue;
            for(unsigned j=0;j<tables.size();++j)r[j]=tables[j].at(a,b);
            int lo=std::max(2*a+1,1+(b-a)/6);
            for(int m=lo;m<=depth;++m){
                ++count[m];++checked;
                outer+=(4*a>=m-3);
                multiple+=(b==2*a+1 && 2*a+3<=m);
                unsigned j=0;
                while(j<tables.size() && !r[j][tables[j].reduce(m)])++j;
                if(j==tables.size())rest.push_back({a,b,m});
                else ++used[j];
            }
        }
    }
    for(int m=2;m<=depth;++m){
        Count x=(m-1)/2;
        assert(count[m]==x*(6*m-2)+x*(x+1)/2);
    }
    std::cout<<"m <= "<<depth<<", finite triples "<<checked<<", half range "<<outer
             <<", first multiples "<<multiple<<'\n';
    Count left=checked;
    std::cout<<"prime  certified  remaining\n";
    for(unsigned j=0;j<std::size(small);++j){
        left-=used[j];
        std::cout<<small[j]<<" "<<used[j]<<" "<<left<<'\n';
    }
    assert(left==rest.size());
    std::cout.flush();
    for(int p:extra){
        if(rest.empty())break;
        Prime test(p,2*p);
        auto end=std::remove_if(rest.begin(),rest.end(),[&](Triple x){
            int m=test.reduce(x.m);
            if(m>=2*p-1)return false; // skip known multiples, a weaker sieve
            return test.value(x.a,x.b,m)!=0;
        });
        rest.erase(end,rest.end());
        std::cout<<p<<" "<<left-rest.size()<<" "<<rest.size()<<std::endl;
        left=rest.size();
    }
    for(auto x:rest)std::cout<<"unresolved "<<2*x.a+1<<" "<<2*x.b+1<<" "<<x.m<<'\n';
    if(!rest.empty())return 1;
    std::cout<<"all certified\n";
}
