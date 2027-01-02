// On request u=a, output Res_v(D^p rho,D^(p+1) rho) as a polynomial in rho.
// F_p^2 sampling and interpolation along parallel additive lines.
#include <cassert>
#include <algorithm>
#include <iostream>
#include <vector>
#include <utility>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
static_assert(sizeof(int)>=4);
int p,m,n,t; // v degree, rho degree bound, and a nonsquare
vector<int> rec;
int red(int a){int y=a%p;return y<0?y+p:y;}
int mult(int a,int b){return red(a*b);}
struct E {
    int x,y;
    E(int a=0,int b=0):x(red(a)),y(red(b)){}
    E operator+(E v)const{return E(x+v.x,y+v.y);}
    E operator-(E v)const{return E(x-v.x,y-v.y);}
    E operator*(E v)const{return E(x*v.x+t*y*v.y,x*v.y+y*v.x);}
    E operator*(int a)const{return E(x*a,y*a);}
    E bar()const{return E(x,-y);}
    E inverse()const{int a=red(x*x-t*y*y);assert(a);return bar()*rec[a];}
    E pow(int n)const{E a=*this,z(1);for(;n;n>>=1){if(n&1)z=z*a;a=a*a;}return z;}
    explicit operator bool()const{return x||y;}
};
using V=vector<E>;
int top(const V& a){
    int j=int(a.size())-1;
    while(j>=0&&!a[j])--j;
    return j;
}
E result(V a,V b) {
    int i=m,j=top(b);
    assert(a[i]);
    if(j==-1)return 0;
    E c=a[i].pow(m-j);
    while(j>0){
        E l=b[j],v=l.inverse();
        for(int k=i;k>=j;--k)if(a[k]){
            E h=a[k]*v;
            for(int z=0;z<j;++z)a[k-j+z]=a[k-j+z]-b[z]*h;
            a[k]=0;
        }
        int k=top(a); if(k<0)return 0;
        c=c*l.pow(i-k);
        if(i&j&1)c=E()-c;
        a.swap(b);
        i=j;j=k;
    }
    return c*b[0].pow(i);
}
// Entries indexed by the exponents of v, rho and u.
using Cube=vector<vector<vector<int>>>;
Cube zero(){
    return Cube(m+3,vector<vector<int>>(n+1,vector<int>(n+1,0)));
}
pair<Cube,Cube> equations(){
    auto a=zero(),b=zero();
    a[0][1][0]=1;
    for(int l=0;l<=p;++l) {
        for(int j=0;j<=m+2;++j)for(int i=0;i<=n;++i)fill(b[j][i].begin(),b[j][i].end(),0);
        // The two weights bound the support. No parity restriction on k alone.
        for(int j=0;j<=m+2;++j)for(int i=0;2*i+3*j<=l+2;++i){
            for(int k=0;2*k+j<=l;++k){
                int x=a[j][i][k];
                if(!x)continue;
                if(k)b[j][i][k-1]+=x*k;
                if(i)b[j+1][i-1][k]+=x*i;
                if(j){
                    b[j-1][i+1][k]+=2*x*j;
                    b[j-1][i+2][k+1]-=2*x*j;
                }
            }
        }
        for(int j=0;j<=m+2;++j)for(int i=0;2*i+3*j<=l+3;++i)
            for(int k=0;2*k+j<=l+1;++k)b[j][i][k]=red(b[j][i][k]);
        if(l!=p)a.swap(b);
    }
    // Verify the smaller support at every u, not only in the selected fibres.
    for(int j=0;j<=m+2;++j)for(int i=0;i<=n;++i)for(int k=0;k<=n;++k) {
        if(2*i+3*j>3*m)assert(!a[j][i][k]);
        if(2*i+3*j>3*m+1)assert(!b[j][i][k]);
    }
    return {std::move(a),std::move(b)};
}
struct Eq {
    vector<vector<int>> h;
    Eq(const Cube& a,int u):h(m+3,vector<int>(n+1)){
        for(int j=0;j<=m+2;++j)for(int i=0;2*i+3*j<=p+3;++i){
            int r=0;
            for(int k=n;k>=0;--k)r=red(r*u+a[j][i][k]);
            if (j>m || 2*i+3*j>3*m+1) assert(!r);
            h[j][i]=r;
        }
    }
    V eval(E z)const{
        V v(m+1);
        for(int j=0;j<=m;++j){
            E y;
            for(int i=(p+3-3*j)/2;i>=0;--i)y=y*z+h[j][i];
            v[j]=y;
        }
        return v;
    }
};
V line(const Eq& A,const Eq& B,int b){
    V v(p);
    // The unique interpolant on F_p is sum_a v(a) (1-(Z-a)^(p-1)).
    for(int a=0;a<p;++a){
        E z(a,b),r=result(A.eval(z),B.eval(z));
        if(!a)v[0]=r;
        int t=1;
        for(int j=p-1;j>0;--j){v[j]=v[j]-r*t;t=mult(t,a);}
    }
    // Translate from Z to rho=Z+b sqrt(t).
    for(int i=p-2;i>=0;--i)for(int j=i;j<p-1;++j)v[j]=v[j]-E(0,b)*v[j+1];
    return v;
}
vector<int> interpolate(const Eq& A,const Eq& B){
    // For a sample line, rho^p-rho = -2b sqrt(t).
    int bound=(m*(3*m+1))/2;
    vector<V> rows;
    V at;
    for(int b=0;b*p*2<=bound+p;++b){
        auto v=line(A,B,b);
        rows.push_back(v);at.push_back(E(0,-2*b));
        if(b){
            for(E& x:v)x=x.bar();
            rows.push_back(v);at.push_back(E(0,2*b));
        }
        if(int(rows.size())*p>bound)break;
    }
    int L=rows.size();
    assert(L<=p&&L*p>bound);
    for(int i=1;i<L;++i)for(int j=L-1;j>=i;--j){
        E a=(at[j]-at[j-i]).inverse();
        for(int k=0;k<p;++k)rows[j][k]=(rows[j][k]-rows[j-1][k])*a;
    }
    V w=rows.back();
    for(int i=L-2;i>=0;--i){
        V v(w.size()+p);
        for(int j=0;j<p;++j)v[j]=rows[i][j];
        for(size_t j=0;j<w.size();++j){
            v[j]=v[j]-at[i]*w[j];
            v[j+1]=v[j+1]-w[j];v[j+p]=v[j+p]+w[j];
        }
        w.swap(v);
    }
    vector<int> z(bound+1);
    for(size_t i=0;i<w.size();++i){
        assert(!w[i].y);
        if(int(i)<=bound)z[i]=w[i].x;else assert(!w[i]);
    }
    // Check against a point off the interpolation grid.
    E a(3,L+1),x;
    for(int i=bound;i>=0;--i)x=x*a+z[i];
    assert(!(x-result(A.eval(a),B.eval(a))));
    return z;
}
int main(){
    while(cin>>p){
        assert(13<=p&&p<=600&&(p%6==1||p%6==5));
        m=(p%6==1?p+2:p-2)/3;n=(p+3)/2;
        rec.assign(p,0);rec[1]=1;
        for(int j=2;j<p;++j)rec[j]=mult(p-p/j,rec[p%j]);
        for(t=2;t<p;++t)if(E(t).pow((p-1)/2).x==p-1)break;
        assert(t<p);
        auto a=equations();
        int u;
        while(cin>>u&&u){
            Eq a0(a.first,u),a1(a.second,u);
            assert(a0.h[m][0]!=0);
            auto z=interpolate(a0,a1);
            for(int x:z)cout<<x<<' ';
            cout<<endl;
        }
    }
}
