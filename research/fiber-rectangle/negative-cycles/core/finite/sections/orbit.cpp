// Coefficients over a small prime field.  All products are exact.
// Original research questions by Yuta Shibahara (corcondor).
// Joint work by Yuta Shibahara and AI. C++17, link GMP.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <sstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <utility>
#include <vector>
#include <gmp.h>
#ifdef NDEBUG
#error Run with assertions
#endif
using namespace std;
using Vec=vector<int>;
using Wide=int64_t;
int p;
int mod(Wide x){
   int v=int(x%p);
   return v<0?v+p:v;
}
bool prime(int n){
   for(int j=2;j*j<=n;++j)if(n%j==0)return false;
   return n>=2;
}
int inv(int x){
   for(int v=1;v<p;++v)if((v*x)%p==1)return v;
   assert(false);
   return 0;
}
void timing(const string& msg){
   cerr<<msg<<" "<<double(clock())/CLOCKS_PER_SEC<<"\n";
}
struct Eq{
   int h,d;
   vector<Vec> a;
   Eq(int t){
      ifstream in("hp"+to_string(p)+"t"+to_string(-t)+".txt");
      assert(in);
      vector<Vec> rows;
      string line;
      while(getline(in,line)){
         istringstream ss(line);
         Vec v;
         int u;
         while(ss>>u){assert(u>=0&&u<p);v.push_back(u);}
         assert(ss.eof());
         if(v.empty())continue;
         if(!rows.empty())assert(v.size()==rows[0].size());
         rows.push_back(move(v));
      }
      h=int(rows.size())-1;
      assert(h>=1&&h<600);
      d=int(rows.front().size())-1;
      assert(d>=1&&d<600);
      a.assign(d+1,Vec(h+1));
      for(int i=0;i<=h;++i)for(int j=0;j<=d;++j)a[j][i]=rows[i][j];
      assert(!a[0][0]&&a[1][0]);
   }
   int limit() const{
      return (p+2)*(p+3)*(6*h+16*d)/12;
   }
};

#include <functional>
#include <climits>
#ifdef __AVX2__
#include <immintrin.h>
#endif
struct Mat {
    int r,c;
    vector<unsigned char> v;
    Mat(int r_,int c_):r(r_),c(c_),v(size_t(r)*c,0){assert(r>0&&c>0);}
    const unsigned char* operator[](int i)const{return v.data()+size_t(i)*c;}
    unsigned char* operator[](int i){return v.data()+size_t(i)*c;}
};
// Two-variable Kronecker substitution. A and B are coefficients modulo p.
// Split large products by rows, including both cross terms in a square.
Mat product(const Mat& A,const Mat& B){
    Mat C(A.r+B.r-1,A.c+B.c-1);
    int block=max(1,9550000/C.c);
    for(int i=0;i<A.r;i+=block)for(int j=(&A==&B?i:0);j<B.r;j+=block){
        bool same=&A==&B && i==j;
        int factor=(&A==&B && i!=j)?2:1;
        int r=min(A.r-i,block),s=min(B.r-j,block);
        uint64_t bound=min(uint64_t(r)*A.c,uint64_t(s)*B.c)*(p-1)*(p-1);
        int width=4;
        while(bound>=(uint64_t(1)<<(8*width)))++width;
        assert(width<=6);
        int n=(r+s-1)*C.c;
        vector<uint8_t> buf;
        mpz_t a,b;
        mpz_inits(a,b,nullptr);
        auto pack=[&](mpz_t value,const Mat& f,int begin,int count){
            buf.assign(size_t(count)*C.c*width,0);
            for(int k=0;k<count;k++)for(int l=0;l<f.c;l++)
                buf[(size_t(k)*C.c+l)*width]=f[begin+k][l];
            mpz_import(value,size_t(count)*C.c,-1,width,-1,0,buf.data());
        };
        pack(a,A,i,r);
        if(!same)pack(b,B,j,s);
        vector<uint8_t>().swap(buf);
        if(same)mpz_mul(a,a,a);else mpz_mul(a,a,b);
        mpz_clear(b);
        assert(mpz_sizeinbase(a,2)<=size_t(n)*8*width);
        buf.assign(size_t(n)*width,0);
        mpz_export(buf.data(),nullptr,-1,width,-1,0,a);
        mpz_clear(a);
        unsigned char* out=C[i+j];
        for(int k=0;k<n;k++){
            uint64_t v=0;
            for(int w=width;w-->0;)v=(v<<8)+buf[size_t(k)*width+w];
            assert(v<=bound);
            out[k]=(out[k]+factor*v)%p;
        }
    }
    return C;
}
Mat power(const Mat& A,int d){
    if(d==1)return A;
    if(d%2)return product(power(A,d-1),A);
    Mat B=power(A,d/2);
    return product(B,B);
}
struct Transition{
    int h,d,w,stride,mr,mc;
    vector<int16_t> coeff;
    Transition(const Eq& f):h(f.h+1),d(f.d+2){
        assert(int64_t(h)*d*(p-1)*(p-1)<INT_MAX);
        Mat base(h,d-1);
        for(int i=0;i<h;i++)for(int j=0;j<d-1;j++)base[i][j]=f.a[j][i];
        auto b=power(base,p-1);
        mr=b.r;mc=b.c;
        w=(d+15)/16*16;
        stride=mc+2*w+2*p;
        coeff.resize(size_t(stride)*mr,0);
        for(int k=0;k<mr;k++)for(int l=0;l<mc;l++)coeff[size_t(k)*stride+w+mc-1-l]=b[k][l];
        timing("coefficient power");
    }
    Vec advance(const Vec& v)const{
        assert(int(v.size())==h*d&&v[0]==0);
        vector<int16_t> a(h*w,0);
        for(int i=0;i<h;i++)for(int j=0;j<d;j++)a[i*w+j]=v[i*d+j];
        Vec nv(h*d,0);
        // Only coefficients at multiples of p in both coordinates are retained.
        for(int u=0;u<h;u++){
            int il=max(0,p*u-mr+1),ir=min(h-1,p*u);
            for(int t=0;t<d;t++){
                int x=w+mc-1-p*t;
                if(x+w<=w || x>=w+mc)continue;
                // The multiplier is zero if p*t exceeds mc+d-2.
                if(p*t>=mc+d-1)continue;
                assert(x>=0 && x+w<=stride);
                int sum=0;
#ifdef __AVX2__
                __m256i accum=_mm256_setzero_si256();
                for(int i=il;i<=ir;i++){
                    auto ax=a.data()+i*w;
                    auto by=coeff.data()+size_t(p*u-i)*stride+x;
                    for(int j=0;j<w;j+=16){
                        __m256i s=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(ax+j));
                        __m256i z=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(by+j));
                        accum=_mm256_add_epi32(accum,_mm256_madd_epi16(s,z));
                    }
                }
                alignas(32) int parts[8];
                _mm256_store_si256(reinterpret_cast<__m256i*>(parts),accum);
                for(int z:parts)sum+=z;
#else
                for(int i=il;i<=ir;i++){
                    auto ax=a.data()+i*w;
                    auto by=coeff.data()+size_t(p*u-i)*stride+x;
                    for(int j=0;j<w;j++)sum+=ax[j]*by[j];
                }
#endif
                nv[u*d+t]=sum%p;
            }
        }
        assert(!nv[0]);
        return nv;
    }
};

vector<Vec> inverse(const Eq& f,int k){
    vector<Vec> a(k+1,Vec(k+2));
    int q=inv(f.a[1][0]);
    for(int i=0;i<=k;i++)for(int j=0;j<=k+1;j++){
        int64_t z=!i&&!j;
        for(int u=0;u<=min(i,f.h);u++){
            int l0=(u?0:2);
            for(int l=l0;l<=min(j+1-u,f.d);l++){
                z-=f.a[l][u]*a[i-u][j+1-u-l];
            }
        }
        a[i][j]=mod(z*q);
    }
    return a;
}
Vec project(const Vec& v,int h,int d,int k,const vector<Vec>& invB){
    Vec y(k);
    for(int r=1;r<=k;r++){
        int64_t z=0;
        for(int i=0;i<min(h,r+1);i++){
            int a=r-i;
            int n=min(d,a+2);
            for(int j=0;j<n;j++)z+=v[i*d+j]*invB[a][a+1-j];
        }
        y[r-1]=mod(z);
    }
    return y;
}
void add(Vec& x,const Vec& y,int s){
    assert(x.size()==y.size());
    if(s)for(size_t i=0;i<x.size();i++)x[i]=mod(x[i]-s*y[i]);
}
void terminal(int t,int width){
    Eq f(t);
    int h=f.h+1,d=f.d+2;
    Transition next(f);
    auto invB=inverse(f,width);
    Vec v(h*d);
    for(int i=0;i<h;i++)for(int j=1;j<d-1;j++)v[i*d+j+1]=j*f.a[j][i]%p;
    vector<Vec> rows,pols,data;
    vector<int> pos;
    int cap=650;
    const string stem="test"+to_string(p)+"t"+to_string(-t);
    for(int r=0;r<=cap;r++){
        Vec u=v,poly(cap+1);
        poly[r]=1;
        for(int i=0;i<r;i++){
            int z=u[pos[i]];
            add(u,rows[i],z);
            add(poly,pols[i],z);
        }
        int m=0;
        while(m<int(u.size()) && !u[m])++m;
        Vec y=project(v,h,d,width,invB);
        if(!r){
            assert(any_of(y.begin(),y.end(),[](int z){return z!=0;}));
            ifstream initial("y"+to_string(p)+"t"+to_string(-t)+".dat");
            if(initial){
                int value;assert((initial>>value)&&!value);
                for(int check:y)assert((initial>>value)&&check==value);
            }
        }
        data.push_back(y);
        if(m==int(u.size())){
            assert(r>0&&poly[r]==1);
            cout<<"p "<<p<<" tau "<<t<<" degree "<<r<<" diagonal "<<width<<endl;
            ofstream g(stem+".txt");
            g<<r<<" "<<width<<"\n";
            for(int i=0;i<=r;i++)g<<poly[i]<<(i==r?'\n':' ');
            for(auto& q:data)for(int i=0;i<width;i++)g<<q[i]<<(i+1==width?'\n':' ');
            assert(g);
            timing("done");
            return;
        }
        int b=inv(u[m]);
        for(int& x:u)x=x*b%p;
        for(int& x:poly)x=x*b%p;
        pos.push_back(m);
        rows.push_back(move(u));
        pols.push_back(move(poly));
        if(r%25==0)timing("iteration "+to_string(r));
        v=next.advance(v);
    }
    assert(false);
}
int main(int argc,char** argv){
    assert(argc>=3&&argc<=4);
    p=atoi(argv[1]);
    int width=atoi(argv[2]);
    assert(prime(p)&&p>=5&&p<60&&width>0&&width<p*p);
    for(int t:{0,-1})if(argc==3||atoi(argv[3])==-t)terminal(t,width);
    return 0;
}
