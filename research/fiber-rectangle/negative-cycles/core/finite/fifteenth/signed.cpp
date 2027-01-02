// For p <= 200000. See fourteenth/blocks.cpp and scan.md for the recurrence.
// Direct second-stage evaluation avoids the two-modulus size bound at large p.
// Exact block convolution in the integer recurrence. See scan.md.
#define main simple_main
#include "../fourteenth/wide.cpp"
#undef main
#include <array>
#include <numeric>
#include <utility>

constexpr int B=512,L=2*B, P=74100737,Q=74592257;
template<int M> int power(int a,int k){
    I y=1;
    for(;k;k/=2,a=I(a)*a%M)if(k&1)y=y*a%M;
    return int(y);
}
using Vec=array<int,L>;
using Quad=array<Vec,4>;
template<int M> struct Blocks{
    Vec w{},rev{};
    vector<Quad> table;
    Quad prev{};
    explicit Blocks(int size): table(size){
        assert(prime(M)&&(M-1)%L==0 && power<M>(3,(M-1)/2)==M-1);
        for(int i=1;i<L;i++)rev[i]=rev[i>>1]/2+(i%2)*B;
        for(int s=1;s<L;s*=2){
            int u=power<M>(3,(M-1)/(2*s));
            w[s]=1;
            for(int j=1;j<s;j++)w[s+j]=I(w[s+j-1])*u%M;
        }
    }
    void trans(Vec& a,bool inverse=false){
        if(inverse)reverse(a.begin()+1,a.end());
        for(int i=0;i<L;i++)if(i<rev[i])swap(a[i],a[rev[i]]);
        for(int s=1;s<L;s*=2)for(int j=0;j<L;j+=2*s)
            for(int i=0;i<s;i++){
                int x=a[j+i],y=I(w[s+i])*a[j+i+s]%M;
                a[j+i]=(x+y>=M?x+y-M:x+y);
                a[j+i+s]=(x-y<0?x-y+M:x-y);
            }
        if(inverse){
            int t=power<M>(L,M-2);
            for(int& x:a)x=I(x)*t%M;
        }
    }
    // Pairs of completed blocks of sum k and k-1.
    Quad begin(int k){
        Quad curr{};
        if(!k)return curr;
        array<array<I,L>,4> raw{};
        for(int i=1;i<k;i++)for(int c=0;c<4;c++)
            for(int j=0;j<L;j++)raw[c][j]+=I(table[i][0][j])*table[k-i][c][j];
        for(int c=0;c<4;c++)for(int j=0;j<L;j++){
            I extra=I(table[0][0][j])*table[k-1][c][j];
            if(k>1)extra+=I(table[k-1][0][j])*table[0][c][j];
            prev[c][j]=(prev[c][j]+extra)%M;
            curr[c][j]=raw[c][j]%M;
        }
        Quad next=curr;
        for(int c=0;c<4;c++){
            trans(prev[c],true);trans(curr[c],true);
            for(int j=0;j<B;j++)curr[c][j]=(curr[c][j]+prev[c][B+j])%M;
        }
        prev=next;
        return curr;
    }
    void save(int k,const Quad& a){
        auto& f=table[k];
        for(int c=0;c<4;c++){
            for(int j=0;j<B;j++)f[c][j]=a[c][j]<0?a[c][j]+M:a[c][j];
            trans(f[c]);
        }
    }
};
I exact(int x,int y){
    static const int inv=power<Q>(P,Q-2);
    I z=x+I(P)*((I(y-x+Q)*inv)%Q);
    if(z>I(P)*Q/2)z-=I(P)*Q;
    return z;
}
int reson(int p,int r,int step){
    int N=step*p;
    assert(N<=400000&&1<=r&&r<=p-2&&I(N)*(p/2)*(p/2)<I(P)*Q/2);
    assert(I(N/B+1)*Q*Q<(1LL<<62));
    Blocks<P> A(N/B+1);Blocks<Q> C(N/B+1);
    vector<int> inv(p);
    inv[1]=1;
    for(int j=2;j<p;j++)inv[j]=p-I(p/j)*inv[p%j]%p;
    int last=r,prevA=0;
    Quad zero{};
    for(int k=0;k*B<=N;k++){
        auto x=A.begin(k),y=C.begin(k);
        Quad h{};
        for(int t=0;t<B && k*B+t<=N;t++){
            const int n=k*B+t;
            if(!n)continue;
            I z=exact(x[0][t],y[0][t]),u=exact(x[1][t],y[1][t]);
            I j=exact(x[2][t],y[2][t]),v=exact(x[3][t],y[3][t]);
            if(k){
                for(int l=1;l<=t;l++){
                    I a=zero[0][l],b=h[0][t-l];
                    z+=2*a*b;
                    u+=a*h[1][t-l]+b*zero[1][l];
                    j+=a*h[2][t-l]+b*zero[2][l];
                    v+=a*h[3][t-l]+b*zero[3][l];
                }
            }else{
                for(int l=1;l<t;l++){
                    I a=h[0][l];
                    z+=a*h[0][t-l];u+=a*h[1][t-l];
                    j+=a*h[2][t-l];v+=a*h[3][t-l];
                }
            }
            int before=(n==1?1:(t?h[0][t-1]:prevA));
            h[0][t]=cen(-I(n)*(2*n-1)*before-z,p);
            h[2][t]=cen(2LL*(n+r)*last-j,p);
            I val=cen((n+r)*I(h[2][t])+v,p);
            if(n%p==0){
                if(n==N){
                    int f=cen(2LL*r*r*(r+1),p);
                    return (cen(val*inv[(f+p)%p],p)+p)%p;
                }
                assert(val==0);
            }else{
                I yy=cen(-val*inv[n%p],p);
                h[3][t]=-val;
                h[1][t]=cen((n+r)*yy,p);
            }
            last=cen(u+h[1][t]+I(r)*h[0][t],p);
        }
        prevA=h[0][B-1];
        if(!k)zero=h;
        A.save(k,h);C.save(k,h);
    }
    abort();
}
int main(int argc,char**argv){
    if(argc!=5)return 2;
    int lo=atoi(argv[1]),hi=atoi(argv[2]),r=atoi(argv[3]),sign=atoi(argv[4]);
    assert(5<=lo&&lo<=hi&&hi<=200000&&1<=r&&r<lo-1&&abs(sign)<=1);
    vector<int> ps;
    for(int p=lo;p<=hi;p++)if(prime(p)&&(!sign||legendre(p,167)*legendre(p,193)==sign))ps.push_back(p);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<(int)ps.size();++i){
        int p=ps[i],x=reson(p,r,1),y=x?-1:solve(p,r,2);
        #pragma omp critical
        {printf("%d %d %d %d\n",p,r,x,y);fflush(stdout);}
    }
}


