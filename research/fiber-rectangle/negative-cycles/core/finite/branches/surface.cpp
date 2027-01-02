// C++17. A second calculation of the equation of the curve over F_41.
// No file input. Write to a scratch file, then run equation.py --compare FILE.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <map>
#include <vector>
using namespace std;
constexpr int p=41, q=p*p, m=13, A=313, B=456;
using F = int;
using VV = array<F,m+1>;
using Key = array<int,3>;
using P = map<Key,int>;
static unsigned short addt[q][q], prod[q][q], opp[q], rev[q];
static int val[A][B], row[B], col[A];
inline F add(F x,F y){return addt[x][y];}
inline F sub(F x,F y){return addt[x][opp[y]];}
inline F mul(F x,F y){return prod[x][y];}
F power(F x,int n){
    F t=1;
    while(n){if(n&1)t=mul(t,x); x=mul(x,x);n>>=1;}
    return t;
}
void init(){
    // Encode a+b*sqrt(3) as a+41*b. Three is a nonsquare.
    for(int i=0;i<q;i++){
        int a=i%p,b=i/p;
        opp[i]=(p-a)%p+p*((p-b)%p);
        for(int j=0;j<q;j++){
            int c=j%p,d=j/p;
            addt[i][j]=(a+c)%p+p*((b+d)%p);
            prod[i][j]=(a*c+3*b*d)%p+p*((a*d+b*c)%p);
        }
    }
    assert(power(3,20)==40);
    for(int i=1;i<q;i++){
        rev[i]=power(i,q-2);
        assert(mul(i,rev[i])==1);
    }
}
P advance_time(const P& a){
    // Coordinates r (rho), v (velocity) and u (time).
    P b;
    for(const auto &term:a){
        auto [i,j,k]=term.first;
        int c=term.second;
        if(i)b[{i-1,j+1,k}]+=c*i;
        if(j){
            b[{i+1,j-1,k}]+=2*c*j;
            b[{i+2,j-1,k+1}]-=2*c*j;
        }
        if(k)b[{i,j,k-1}]+=c*k;
    }
    P z;
    for(auto t:b)if(t.second%p)z[t.first]=(t.second%p+p)%p;
    return z;
}
using Tab = array<VV,23>;
Tab at_time(const P& f,F u,int n){
    Tab b{};
    for(auto d:f){
        auto [i,j,k]=d.first;
        assert(2*i+3*j<=n+2 && 2*k+j<=n && i<23 && j<=m);
        if(j==m)assert(i==0);
        b[i][j]=add(b[i][j],mul(d.second,power(u,k)));
    }
    return b;
}
VV at_position(const Tab& b,F r){
    VV a{};
    for(int i=22;i>=0;--i)for(int j=0;j<=m;++j)
        a[j]=add(mul(a[j],r),b[i][j]);
    return a;
}
F resultant(VV f,VV g){
    int a=m,b=m;
    F z=1;
    assert(f[a] && g[b]);
    for(;;){
        if(!b)return mul(z,power(g[0],a));
        for(int i=a;i>=b;--i)if(f[i]){
            F t=mul(f[i],rev[g[b]]);
            for(int j=0;j<=b;j++)f[i-b+j]=sub(f[i-b+j],mul(t,g[j]));
        }
        int r=b-1;
        while(r>=0 && !f[r])--r;
        if(r<0)return 0;
        if((a&1)&&(b&1))z=opp[z];
        z=mul(z,power(g[b],a-r));
        swap(f,g);a=b;b=r;
    }
}
void recover(int n,int *x,int *y){
    // Newton divided differences, then ordinary monomials.
    for(int i=1;i<n;i++)for(int j=n-1;j>=i;j--)
        y[j]=mul(sub(y[j],y[j-1]),rev[sub(x[j],x[j-i])]);
    for(int i=n-2;i>=0;i--)for(int j=i;j<n-1;j++)
        y[j]=sub(y[j],mul(x[i],y[j+1]));
}
int main(){
    init();
    P f{{{1,0,0},1}};
    for(int i=0;i<p;i++)f=advance_time(f);
    P g=advance_time(f);
    for(int i=0;i<A;i++)col[i]=i;
    int count=0;
    for(int u=1;u<q && count<B;u++){
        Tab F0=at_time(f,u,41), G0=at_time(g,u,42);
        if(!F0[0][m] || !G0[0][m])continue;
        row[count]=u;
        int a[A];
        for(int i=0;i<A;i++)
            a[i]=resultant(at_position(F0,col[i]),at_position(G0,col[i]));
        recover(A,col,a);
        for(int i=0;i<A;i++)val[i][count]=a[i];
        count++;
    }
    assert(count==B);
    for(int i=0;i<A;i++)recover(B,row,val[i]);
    // Divide by r u^14 and normalize the top corner.
    F top=val[248][367];assert(top&&top<p);
    int terms=0;
    for(int i=0;i<A;i++)for(int j=0;j<B;j++)if(val[i][j]){
        assert(i>=1 && i<=248 && j>=14 && j<=367 && val[i][j]<p);
        assert((i-1+j-14)%2==0);
        printf("%d %d %d\n",i-1,j-14,mul(val[i][j],rev[top]));
        terms++;
    }
    assert(terms==23261);
}
