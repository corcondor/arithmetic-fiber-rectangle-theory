// Finite arithmetic for the Hasse labels and the centred Taylor equations.
// No external mathematical libraries. Run with assertions enabled.
#include <array>
#include <cassert>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
int p;
template<int d>
struct Field {
    static array<int,d> mod;
    array<int,d> x{};
    static int res(long long a) { int v=static_cast<int>(a%p); return v<0?v+p:v; }
    Field(int a=0) {x[0]=res(a);}
    bool operator==(const Field& b) const {return x==b.x;}
    explicit operator bool() const {
        for(int v:x)if(v)return true;
        return false;
    }
    Field operator+(Field b) const {
        for(int i=0;i<d;++i) {int v=b.x[i]+x[i];b.x[i]=v<p?v:v-p;}
        return b;
    }
    Field operator-(Field b) const {
        for(int i=0;i<d;++i) {int v=x[i]-b.x[i];b.x[i]=v<0?v+p:v;}
        return b;
    }
    Field operator-()const{return Field()-*this;}
    Field operator*(const Field& b) const {
        if constexpr(d==1) return Field(x[0]*b.x[0]);
        if (!*this || !b)return Field();
        long long a[2*d-1]={};
        for(int i=0;i<d;++i)for(int j=0;j<d;++j)a[i+j]+=x[i]*b.x[j];
        for(int k=2*d-2;k>=d;--k)if(a[k]) {
            int u=res(a[k]);
            for(int i=0;i<d;++i)a[k-d+i]-=mod[i]*u;
        }
        Field r;for(int i=0;i<d;++i)r.x[i]=res(a[i]);return r;
    }
    Field operator*(int b) const {
        Field z; for(int i=0;i<d;++i)z.x[i]=res(1LL*x[i]*b);
        return z;
    }
    friend Field operator*(int b,Field z){return z*b;}
    Field& operator+=(Field b){return *this=*this+b;}
    Field& operator-=(Field b){return *this=*this-b;}
    Field power(uint64_t e) const {
        Field z(1),a=*this;
        for(;e;e>>=1) {if (e&1)z=z*a;a=a*a;}
        return z;
    }
    Field inverse() const {
        uint64_t m=1;
        for(int i=0;i<d;++i)m*=p;
        auto z=power(m-2);
        assert(z * (*this) == Field(1));
        return z;
    }
    Field operator/(Field a)const{return *this*a.inverse();}
    friend ostream& operator<<(ostream& o,Field a){
        for(int i=0;i<d;++i){if(i)o<<",";o<<a.x[i];}
        return o;
    }
};
template<int d> array<int,d> Field<d>::mod{};
