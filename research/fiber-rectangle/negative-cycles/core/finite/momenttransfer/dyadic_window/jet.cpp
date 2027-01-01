#include <algorithm>
#include <iostream>
#include <cstdint>
#include <vector>
using namespace std;
#include <cstdlib>

// Arithmetic in (Z/2^128)[omega]/(omega^2+omega+1).
// Unsigned __uint128_t gives exact coefficients modulo 2^128.
constexpr int BITS = 128;
using U=__uint128_t;
struct T {
 U a,b;
 T(U a0=0,U b0=0):a(a0),b(b0){}
 T operator+(T z)const{return T(a+z.a,b+z.b);}
 T operator-(T z)const{return T(a-z.a,b-z.b);}
 T operator-()const{return T(-a,-b);}
 T operator*(T z)const{U ac=a*z.a,bd=b*z.b;return T(ac-bd,(a+b)*(z.a+z.b)-ac-2*bd);}
 bool operator==(T z)const{return a==z.a && b==z.b;}
 T& operator+=(T z){a+=z.a;b+=z.b;return *this;}
 explicit operator bool() const {return a||b;}
};
T operator*(U k,T z){return T(k*z.a,k*z.b);}
T operator+(U k,T z){return T(k+z.a,z.b);}

// P stores a Laurent polynomial in y, exponents l through h().
struct P {
    int l=0;
    vector<T> f;
    P(T c=0):l(0),f(1,c) {}
    P(int i,int j):l(i),f(j-i+1,0){}
    int h() const { return l+int(f.size())-1; }
    T get(int i)const{return i<l||i>h()?0:f[i-l];}
    T& operator[](int i){return f[i-l];}
    void trim(){
        while(f.size()>1 && f.back()==0)f.pop_back();
        if(!f[0] && f.size()>1){
            int j=0;
            while(j+1<int(f.size()) && f[j]==0)++j;
            f.erase(f.begin(),f.begin()+j);l+=j;
        }
    }
    P shifted(int i)const{P a=*this;a.l+=i;return a;}
    P& add(const P& b,T c=1){
        if (l>b.l){f.insert(f.begin(),l-b.l,0);l=b.l;}
        if (h()<b.h())f.resize(b.h()-l+1);
        for(int j=b.l;j<=b.h();++j)(*this)[j]+=c*b.get(j);
        trim();return *this;
    }
    P operator+(const P& b)const{P a=*this;return a.add(b);}
    P operator-(const P& b)const{P a=*this;return a.add(b,-1);}
    P operator*(const P& b)const{
        P a(l+b.l,h()+b.h());
        for(int j=0;j<int(f.size());++j){
            T c=f[j];if(!c)continue;
            for(int i=0;i<int(b.f.size());++i) a.f[i+j]+=c*b.f[i];
        }
        a.trim();return a;
    }
    // d/dx = 1/(1-2y) d/dy
    P dx()const{
        P a(l-1,h()+BITS);
        T c=0;
        for(int i=a.l;i<=a.h();++i){ c=2*c+T(i+1)*get(i+1);a[i]=c; }
        if(c)abort();
        a.trim();return a;
    }
};
P one(T(1)),y=one.shifted(1),z=one-y;
P D(const P& a){P b=a.dx();return b.shifted(1)-b.shifted(2);}
// Compute (W/z)^3 by fixed point iteration and check the equation.
P W3(){
    P b=one;
    for(int i=0;i<=2*BITS;++i){
        P w=b-b.shifted(1),v=w*w.dx(),r=y+b*v;
        r.add((w*v.dx()).shifted(1),-2);
        P t=r-b;
        if(i==2*BITS && (t.f.size()!=1||t.f[0]))abort();
        b=r;
    }
    return b*b*b;
}
// Compute U=KG, check the fixed point, then take the H residue.
T R(const P& b,T m){
    P K=b.shifted(-2)-b.shifted(-1);
    T f=2*m*m*(m+1);
    P u=K,g;
    for(int i=0;i<=BITS;++i){
        P t=D(u);t.add(u*u,f);
        g=one;g.add(u,-2*(3*m*m+2*m));g.add(t,2*(3*m+1));g.add(D(t),-2);g.add(u*t,-2*f);
        P nu=K*g;
        if(i==BITS) {P t=nu-u;if(t.f.size()!=1||t.f[0])abort();}
        u=nu;
    }
    P a=b*g;
    return a.get(2)-2*a.get(1);
}
// Split the bits of m into two coordinates.
T embed(int m){
    U a=0,b=0;
    for(int j=0;m;++j,m>>=2){a+=U(m&1)<<j;b+=U((m>>1)&1)<<j;}
    return T(a,b);
}
int main(){
    P b=W3();
    for(int m=0;m<140;++m){
        T r=R(b,embed(m));
        cout<<m<<" "<<uint64_t(r.a>>64)<<" "<<uint64_t(r.a)<<" "<<uint64_t(r.b>>64)<<" "<<uint64_t(r.b)<<endl;
    }
}
