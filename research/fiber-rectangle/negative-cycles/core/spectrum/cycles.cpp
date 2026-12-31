// Independent square classes of discriminants for the ODE polynomials.
// Original questions by Yuta Shibahara (corcondor). Joint work with AI.
// Standard C++17. Keep assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <sstream>
#include <vector>
#ifdef NDEBUG
#error Enable all assertions
#endif
using namespace std;
using U=uint32_t;
using W=int64_t;
using Vec=vector<int>;
constexpr int M=257;
int p;
bool prime(int n){
    if(n<2)return false;
    for(int i=2;i*i<=n;++i)if(n%i==0)return false;
    return true;
}
int mod(W v){
    int a=int(v%p);
    return a<0?a+p:a;
}
int fpow(int x,int n){
    int y=1;
    while(n>0){
        if(n%2)y=y*x%p;
        n/=2;x=x*x%p;
    }
    return y;
}
int inv(int x){assert(x);return fpow(x,p-2);}
int chi(int a){
    a=mod(a);
    if(!a)return 0;
    int b=fpow(a,(p-1)/2);
    assert(b==1 || b==p-1);
    return b==1?1:-1;
}
int disc(const Vec &f){
    int n=int(f.size())-1;
    if(f[n]==0)return 0;
    Vec a=f,b(n);
    for(int j=1;j<=n;j++)b[j-1]=(j*f[j])%p;
    int d=inv(f[n]);
    if((n*(n-1)/2)%2)d=p-d;
    int m=n-1;
    while(m>0){
        int u=inv(b[m]);
        for(int j=n;j>=m;j--){
            int c=a[j]*u%p;
            for(int i=0;i<m;i++)a[i+j-m]=mod(a[i+j-m]-c*b[i]);
        }
        int r=m-1;
        while(r>=0 && !a[r])--r;
        if(r<0)return 0;
        if((n*m)%2)d=p-d;
        d=d*fpow(b[m],n-r)%p;
        swap(a,b);n=m;m=r;
    }
    return d*fpow(b[0],n)%p;
}
pair<Vec,Vec> series(){
    Vec w(M+1),v(M+1),s(M+2),k(M+1);
    w[1]=1;
    for(int i=1;i<=M;i++){
        W a=0,b=0;
        for(int j=1;j<i;j++)a+=W(1-2*j)*w[i-j]*v[j];
        if(i>1)w[i]=mod(a);
        for(int j=1;j<=i;j++)b+=W(j)*w[j]*w[i+1-j];
        v[i]=mod(b);
    }
    Vec B=w;
    for(int t=0;t<3;t++){
        Vec b(M+1);
        for(int j=1;j<=M;j++){
            W x=0;
            for(int i=1;i<=j;i++)x+=W(w[i])*(j+1-i)*B[j+1-i];
            b[j]=mod(x);
        }
        B.swap(b);
    }
    for(int j=2;j<=M+1;j++){
        W x=0;
        for(int i=1;i<j;i++)x+=W(w[i])*w[j-i];
        s[j]=mod(x);
    }
    for(int j=1;j<=M;j++){
        W x=0;
        for(int i=1;i<=j;i++)x+=W(w[i])*s[j+2-i];
        k[j]=mod(x);
    }
    return {B,k};
}
struct Block {
    alignas(64) U c[M+1]{};
};
vector<Vec> polys(){
    assert(p>M+1 && p<=4000);
    assert(uint64_t(M)*(p-1)*(p-1)<(uint64_t(1)<<32));
    auto [B,K]=series();
    vector<Block> a(M),b(M);
    for(int j=0;j<M;++j)a[j].c[0]=B[j+1];
    vector<Vec> out(M+1);
    for(int r=1;r<M;r++){
        for(int d=0;d<M-r;d++){
            U* y=b[d].c;
            fill_n(y,r+1,0);
            for(int i=0;i<=d;i++){
                const U* v=a[i].c;
                U z=U(mod(2LL*(r+d+2)*(r+i)*(r+i)*K[d-i+1]));
                for(int j=0;j<r;j++)y[j]+=z*v[j];
            }
            y[0]%=p;
            for(int j=1;j<=r;j++)y[j]=U((uint64_t(y[j])+(d+1)*a[d+1].c[j-1])%p);
        }
        a.swap(b);
        Vec f(r+1);
        int scale=fpow(4,r);
        for(int j=0;j<=r;++j)f[j]=scale*a[0].c[j]%p;
        assert(f[0]);
        out[r+1].swap(f);
    }
    return out;
}

int gcddeg(Vec a,Vec b){
    while(!b.empty() && !b.back())b.pop_back();
    while(!b.empty()){
        int m=int(b.size())-1;
        if(!m)return 0;
        int u=inv(b[m]);
        for(int j=int(a.size())-1;j>=m;j--){
            int c=a[j]*u%p;
            for(int i=0;i<m;i++)a[i+j-m]=mod(a[i+j-m]-c*b[i]);
        }
        a.resize(m);
        while(!a.empty() && !a.back())a.pop_back();
        swap(a,b);
    }
    assert(!a.empty());
    return int(a.size())-1;
}
void verify_shape(const Vec& f,const Vec& shape){
    int n=int(f.size())-1;
    assert(n>=3&&n<M&&f[n]&&disc(f));
    assert(!shape.empty() && accumulate(shape.begin(),shape.end(),0)==n);
    assert(shape.front()>0&&is_sorted(shape.begin(),shape.end()));
    // For each divisor d of a proposed degree, compare the degrees of
    // gcd(f, X^(p^d)-X). The difference count over proper divisors
    // recovers every requested multiplicity. Their sum exhausts n.
    Vec target(n+1,-1);
    for(int t:shape)for(int d=1;d<=t;++d)if(t%d==0){
        int total=0;
        for(int u:shape)if(d%u==0)total+=u;
        target[d]=total;
    }
    assert(p>n+1 && p<=4000);
    // Companion action. c(X) represents X^n (mod f).
    Vec c(n),h(n);
    U scale=U(p-inv(f[n]));
    for(int j=0;j<n;++j)c[j]=int(scale*f[j]%p);
    h[0]=1;
    vector<Vec> basis;
    // The reciprocal gives floor(x/p) or one less for 0 <= x < 2^32.
    uint64_t recip=(uint64_t(1)<<32)/U(p);
    auto reduce=[&](U x){
        U r=x-U((uint64_t(x)*recip)>>32)*U(p);
        return int(r>=U(p)?r-p:r);
    };
    for(int i=0;i<n;++i){
        basis.push_back(h);
        if(i==n-1)break;
        for(int k=0;k<p;++k){
            U last=U(h[n-1]);
            for(int j=n-1;j>0;--j)h[j]=reduce(h[j-1]+last*c[j]);
            h[0]=reduce(last*c[0]);
        }
    }
    Vec a(n);a[1]=1;
    vector<U> temp(n);
    for(int d=1;d<=shape.back();++d){
        fill(temp.begin(),temp.end(),0);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)temp[j]+=a[i]*basis[i][j];
        for(int i=0;i<n;i++)a[i]=reduce(temp[i]);
        if(target[d]>=0){
            Vec u=a;u[1]=mod(u[1]-1);
            assert(gcddeg(f,u)==target[d]);
        }
    }
}

Vec polynomial(int m){
    int n=m-1;
    assert(n>=3 && p>m+1&&p<=4000);
    // Run expansion of the principal minors, using the final occupied interval.
    auto [B,K]=series();
    Vec coef(m+1);
    for(int j=1;j<=n;j++)coef[j]=mod(W(j-m)*inv(mod(2LL*(j+1)*j*j)));
    vector<Vec> v(n+1);
    v[0]={1};
    for(int j=1;j<=n;j++){
        Vec h(j+1);
        copy(v[j-1].begin(),v[j-1].end(),h.begin());
        int z=1;
        for(int d=1;d<=j;++d){
            z=z*coef[j-d+1]%p;
            int w=d==j?mod(W(2)*B[d+1]*inv(d+2)):K[d+1];
            if(d%2)w=mod(-w);
            w=w*z%p;
            const auto& g=v[max(0,j-d-1)];
            for(int i=0;i<int(g.size());++i)h[d+i]=(h[d+i]+w*g[i])%p;
        }
        v[j].swap(h);
    }
    assert(v[n][0]==1);
    return v[n];
}
void shapes(const string& file,int end){
    ifstream in(file);
    assert(in);
    string line;
    int count=0,distinct=0,top=0;
    vector<bool> seen(4001,false);
    vector<bool> swap_seen(M+1,false),long_seen(M+1,false);
    vector<bitset<M>> possible(M+1);
    for(int m=4;m<=end;m++)for(int j=0;j<m;j++)possible[m].set(j);
    while(getline(in,line)){
        istringstream is(line);
        int m,x;
        is>>m>>p;
        assert(is&&m>=4&&m<=end&&p>m+1&&p<=4000&&prime(p));
        Vec t;
        while(is>>x)t.push_back(x);
        assert(is.eof()&&!t.empty());
        int n=m-1;
        auto f=polynomial(m);
        verify_shape(f,t);
        ++count;top=max(top,p);
        if(!seen[p]){seen[p]=true;++distinct;}
        bitset<M> sums;
        sums.set(0);
        int even=0;
        for(int d:t){
            sums|=sums<<d;
            if(2*d>n&&d<n&&prime(d))long_seen[m]=true;
            if(d%2==0)even++;
        }
        possible[m]&=sums;
        if(even==1&&find(t.begin(),t.end(),2)!=t.end())swap_seen[m]=true;
    }
    for(int m=4;m<=end;m++){
        assert(possible[m].count()==2 && possible[m][0] && possible[m][m-1]);
        assert(swap_seen[m]&&long_seen[m]);
    }
    cout<<"m = 4.."<<end<<", cycle partitions "<<count<<", distinct primes "<<distinct
        <<", largest "<<top<<'\n';
    cout<<"Irreducible, primitive, transposition: "<<end-3<<"/"<<end-3<<endl;
}

void characters(){
    const int cap=350;
    Vec labels;
    for(int m=4;m<=M;m++)labels.push_back(m);
    labels.push_back(-1);
    for(int q=2;q<=M;q++)if(prime(q))labels.push_back(-q);
    int n=int(labels.size());
    assert(n<=cap);
    vector<bitset<cap>> rows(n);
    int rank=0, good=0;
    for(p=263;p<4000;p++){
        if(!prime(p))continue;
        auto f=polys();
        // One independent Hessenberg computation at each tested prime.
        int m=4+(p%254);
        Vec h=polynomial(m);
        for(int k=0;k<m;k++)assert(f[m][k]==h[k]*f[m][0]%p);
        assert(chi(disc(f[3]))==chi(481));
        bitset<cap> r;
        bool ok=true;
        for(int i=0;i<n;i++){
            int v=labels[i],d=v>0?disc(f[v]):(v==-1?-1:-v);
            int u=chi(d);
            if(!u){ok=false;break;}
            r.set(i,u<0);
        }
        if(!ok)continue;
        good++;
        for(int i=0;i<n;i++)if(r.test(i)){
            if(!rows[i].test(i)){
                rows[i]=r;rank++;

                break;
            }
            r^=rows[i];
        }
        if(rank==n || good>=n+20)break;
    }
    cout<<"Columns "<<n<<" rank "<<rank<<", good "<<good<<", last prime "<<p<<endl;
    assert(rank==310 && rank==n && good==311 && p==3673);
}

int main(){
    shapes("cycles.dat",M);
    characters();
    cout<<"All tests passed."<<endl;
}
