// Exact two-variable polynomial and Cartier checks for p=13,17.
// c++ -std=c++17 -O3 states.cpp -o states && ./states
#ifdef NDEBUG
#error Assertions are part of this proof.
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;

static int p;
int mod(int x) { return (x%p+p)%p; }
int inv(int x) {
    for(int i=1;i<p;i++) if(mod(i*x)==1) return i;
    assert(false);
    return 0;
}
using Row=vector<int>;
struct Poly {
    int h,d;
    vector<Row> a;
    Poly(int h=1,int d=1): h(h), d(d), a(h,Row(d)) {}
    Row &operator[](int i){return a[i];}
    const Row &operator[](int i)const{return a[i];}
    int get(int i,int j)const{
        return (i>=0&&j>=0&&i<h&&j<d)?a[i][j]:0;
    }
    void reduce(){for(auto &r:a) for(int &x:r)x=mod(x);}
    Poly shift(int i,int j=0)const{
        Poly b(h+i,d+j);
        for(int u=0;u<h;u++)copy(a[u].begin(),a[u].end(),b[u+i].begin()+j);
        return b;
    }
    Poly dx()const{
        Poly b(h-1,d);
        for(int u=1;u<h;u++) for(int j=0;j<d;j++)b[u-1][j]=mod(u*a[u][j]);
        return b;
    }
};
Poly add(const Poly &a,const Poly &b,int f=1){
    Poly c(max(a.h,b.h),max(a.d,b.d));
    for(int i=0;i<c.h;i++)for(int j=0;j<c.d;j++)
        c[i][j]=mod(a.get(i,j)+f*b.get(i,j));
    return c;
}
Poly operator*(const Poly &a,const Poly &b){
    assert(1LL*min(a.h,b.h)*min(a.d,b.d)*(p-1)*(p-1)<(1LL<<31));
    Poly c(a.h+b.h-1,a.d+b.d-1);
    for(int i=0;i<a.h;i++)for(int j=0;j<a.d;j++)if(a[i][j]){
        int v=a[i][j];
        for(int k=0;k<b.h;k++){
            int *out=c[i+k].data()+j;
            const int *in=b[k].data();
            for(int l=0;l<b.d;l++)out[l]+=v*in[l];
        }
    }
    c.reduce();
    return c;
}
Poly readpoly(istream &in,int h,int d){
    Poly a(h,d);
    for(auto &r:a.a){
        string s;in>>s;
        assert(int(s.size())==d);
        for(int j=0;j<d;j++){
            int u=string("0123456789ABCDEFG").find(s[j]);
            assert(0<=u && u<p);
            r[j]=u;
        }
    }
    return a;
}
void divisible(Poly A,const Poly &P){
    // Lexicographic division by P(x^p,Y), without truncating higher Y powers.
    int m=P.h-1,n=P.d-1;
    while(n>=0&&!P[m][n])--n;
    assert(n>=0);
    int u=inv(P[m][n]);
    for(int i=A.h-1;i>=0;i--){
        for(int j=A.d-1;j>=0;j--)if(mod(A[i][j])){
            assert(i>=p*m&&j>=n);
            int b=mod(A[i][j])*u%p;
            for(int k=0;k<=m;k++){
                int *o=A[i-p*(m-k)].data()+j-n;
                for(int l=0;l<P.d;l++){
                    if(j-n+l<A.d)o[l]-=b*P[k][l];
                    else assert(!P[k][l]);
                }
            }
            assert(mod(A[i][j])==0);
        }
    }
}
void identities(istream &in,const Poly &P,int t){
    int h=P.h,d=P.d-1;
    Poly q=readpoly(in,h,d),Q(p*h,d),R(p*h,d),S(p*h,d);
    for(int i=0;i<h;i++)Q[p*i]=q[i];
    for(Poly* a:{&R,&S})for(int j=0;j<p;j++){
        Poly u=readpoly(in,h,d);
        for(int i=0;i<h;i++)(*a)[p*i+j]=u[i];
    }
    assert(Q[0][0] && !R[0][0] && R[1][0]==Q[0][0] && !S[0][0]);
    Poly S0=S,T=S;
    for(int i=0;i<S.h;i++)for(int j=0;j<d;j++){
        if(i%p) S0[i][j]=0;
        T[i][j]=mod(-2*(i+t)*(i+2*t+1)*S[i][j]);
    }
    divisible(add(S0,Q.shift(0,1),-1),P);
    Poly rr=R*R.dx(),q2=Q*Q;
    divisible(add(q2*add(R,Q.shift(1),-1),R*add(rr,rr.dx().shift(1),-2),-1),P);
    divisible(add((q2*Q*S).shift(2),R*R*R*add(Q,T),-1),P);
}

// A[i][k+1] represents u^i z^(i+k), k>=-1.
Poly step(const Poly &A,const Poly &power){
    Poly B(A.h,A.d);
    for(int i=0;i<A.h;i++)for(int j=0;j<A.d;j++)if(A[i][j]){
        for(int u=0;u<B.h;u++)for(int v=0;v<B.d;v++)
            B[u][v]+=A[i][j]*power.get(p*u-i,p*v-j);
    }
    B.reduce();
    assert(!B[0][0]);
    return B;
}
Row diagonal(const Poly &A,const Poly &P,int k){
    Poly a(k+1,k+1);
    int u=inv(P[0][1]);
    for(int i=0;i<=k;i++)for(int j=0;j<=k;j++){
        int z=A.get(i,j-i+1);
        for(int r=0;r<=i;r++)for(int s=0;s<=j;s++)
            if(r||s) z-=a[i-r][j-s]*P.get(r,s-r+1);
        a[i][j]=mod(z)*u%p;
    }
    Row v(k);
    for(int i=1;i<=k;i++)v[i-1]=a[i][i];
    return v;
}
void orbit(const Poly &P,const Row &b,int period){
    int d=int(b.size())-1, k=(p-1)/2;
    Poly A(P.h,P.d+1),power=P,check(P.h,P.d+1);
    assert(P[0][0]==0&&P[0][1]&&b[d]==1&&b[0]==0);
    for(int i=0;i<P.h;i++)for(int j=1;j<P.d;j++)A[i][j+1]=mod(j*P[i][j]);
    for(int i=1;i<p-1;i++)power=power*P;
    vector<Row> z;
    for(int j=0;j<=d;j++){
        z.push_back(diagonal(A,P,k));
        check=add(check,A,b[j]);
        if(j<d)A=step(A,power);
    }
    for(auto &r:check.a)for(int x:r)assert(!x);
    // Certify period of the full numerator state via the same monic relation.
    Row c(d);c[1]=1;
    for(int it=0;it<period;it++){
        int x=c[d-1];
        for(int j=d-1;j>=0;j--)c[j]=mod((j?c[j-1]:0)-x*b[j]);
    }
    for(int i=0;i<d;i++)assert(c[i]==(i==1));
    Row counts(k);
    for(int i=0;i<=period;i++){
        if(i+1>=int(z.size())){
            int ix=i+1-d;
            Row y(k);
            for(int j=0;j<d;j++)for(int a=0;a<k;a++)y[a]-=b[j]*z[ix+j][a];
            for(int &x:y)x=mod(x);
            z.push_back(y);
        }
        int j=0;
        while(j<k&&z[i][j]==z[i+1][j])j++;
        assert(j<k);
        counts[j]++;
    }
    assert(z[period+1]==z[1]);
    cout<<"degree "<<d<<", period from a=2 "<<period<<", k counts including a=1:";
    for(int x:counts)cout<<" "<<x;
    cout<<endl;
}
int main(){
    static_assert(sizeof(int)>=4);
    for(int prime:{13,17}) for(int t:{0,-1}){
        p=prime;
        ifstream in("p"+to_string(p)+"t"+to_string(-t)+".txt");
        int a,b,h,d,period,n;
        in>>a>>b>>h>>d>>period>>n;
        assert(in && a==p && b==t && h>0 && h<=36 && d>1&&d<=44);
        assert(n>=2 && n<=25 && period>0 && period<1000000);
        Row coeff(n+1);
        for(int &x:coeff){in>>x;assert(in&&x>=0&&x<p);}
        Poly P=readpoly(in,h,d);
        identities(in,P,t);
        string end;assert(!(in>>end));
        cout<<"p="<<p<<", t="<<t<<", equations OK, ";
        orbit(P,coeff,period);
    }
}
