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
// Add the window [first,last) of A*B with output origin first.
// Recursively split only terms that would overflow a 32-bit slot.
void polyadd(int* out,int first,int last,const int* a,int n,const int* b,int m){
   assert(first>=0);
   if(!n||!m||first>=last||first>n+m-2)return;
   last=min(last,n+m-1);
   if(n>m){swap(a,b);swap(n,m);}
   if(Wide(n)*(p-1)*(p-1)>numeric_limits<uint32_t>::max() || m>5500000){
       int h=m/2;
       polyadd(out,first,last,a,n,b,h);
       if(last>h)polyadd(out+max(0,h-first),max(0,first-h),last-h,a,n,b+h,m-h);
       return;
   }
   if(Wide(n)*m<15000 || n<=4){
       for(int t=first;t<last;++t){
           int v=out[t-first];
           for(int i=max(0,t-m+1);i<=min(t,n-1);++i)v+=a[i]*b[t-i];
           out[t-first]=v%p;
       }
       return;
   }
   mpz_t A,B;
   mpz_inits(A,B,nullptr);
   mpz_import(A,n,-1,4,0,0,a);
   mpz_import(B,m,-1,4,0,0,b);
   mpz_mul(A,A,B);
   mpz_clear(B);
   assert(mpz_sizeinbase(A,2)<=size_t(n+m-1)*32);
   vector<uint32_t> temp(n+m);
   mpz_export(temp.data(),nullptr,-1,4,0,0,A);
   mpz_clear(A);
   for(int t=first;t<last;++t)out[t-first]=(out[t-first]+Wide(temp[t]))%p;
}
void acc(Vec& dest,int l,int r,const Vec& A,int i,int n,const Vec& B,int m,int sh=0){
   l=max(l,i+sh);
   if(l>=r)return;
   polyadd(dest.data()+l,l-i-sh,r-i-sh,A.data()+i,n,B.data(),m);
}
// Triangular divide and conquer. F=W/x, K=F^2 during this recursion.
void initial(int l,int r,Vec& f,Vec& g,Vec& k){
   if(r-l==1){
       k[l]=(k[l]+(l?2*f[l]:1))%p;
       g[l]=mod(-Wide(l+2)*(2*l+1)%p*k[l]*((p+1)/2));
       return;
   }
   int m=l+(r-l)/2;
   initial(l,m,f,g,k);
   acc(k,m,r,f,l,m-l,f,min(m,r-l));
   acc(k,m,r,f,l,m-l,f,min(l,r-l));
   acc(f,m,r,f,l,m-l,g,min(m,r-l),1);
   acc(f,m,r,g,l,m-l,f,min(l,r-l),1);
   initial(m,r,f,g,k);
}
void fixed_section(int l,int r,Vec& a,Vec& b,const Vec& K,int t){
   if(r-l==1){b[l]=mod(-2LL*(l+t)*(l+2*t+1)%p*a[l]);return;}
   int m=l+(r-l)/2;
   fixed_section(l,m,a,b,K,t);
   acc(a,m,r,b,l,m-l,K,r-l-1,1);
   fixed_section(m,r,a,b,K,t);
}
Vec cube(int n){
   Vec f(n),k(n),g(n);
   f[0]=1;
   initial(0,n,f,g,k);
   fill(g.begin(),g.end(),0);
   polyadd(g.data(),0,n,f.data(),n,k.data(),n);
   return g;
}
Vec section(const Vec& K,int t){
   int n=int(K.size());
   Vec a(n+1),b(n+1);
   copy(K.begin(),K.end(),a.begin()+1);
   fixed_section(0,n+1,a,b,K,t);
   Vec y;
   for(int i=0;i<=n;i+=p)y.push_back(a[i]);
   return y;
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
Vec mul(const Vec& a,const Vec& b,int n){
   Vec v(n);
   polyadd(v.data(),0,n,a.data(),int(a.size()),b.data(),int(b.size()));
   return v;
}
void identity(const Eq& f,const Vec& Y){
   int n=f.limit()+1;
   assert(int(Y.size())>=n&&Y[0]==0);
   int m=1;
   while(m*m<f.d+1)++m;
   vector<Vec> b(m+1);
   b[0]={1};
   b[1]=Vec(Y.begin(),Y.begin()+n);
   for(int i=2;i<=m;i++)b[i]=mul(b[i-1],b[1],n);
   Vec a(n);
   assert(Wide(p-1)*(p-1)*(f.h+1)*m+p<1000000000);
   for(int j=f.d/m;j>=0;--j){
      if(j<f.d/m)a=mul(a,b[m],n);
      for(int k=0;k<m && j*m+k<=f.d;k++){
         const Vec& v=f.a[j*m+k];
         const int* u=b[k].data();
         for(int i=0;i<=f.h;++i)if(v[i]){
            int z=v[i], len=min(n-i,int(b[k].size()));
            int* dest=a.data()+i;
            for(int l=0;l<len;l++)dest[l]+=z*u[l];
         }
      }
      for(int& x:a)x%=p;
   }
   for(int i=0;i<n;++i){
      if(a[i])cerr<<"Error at "<<i<<" value "<<a[i]<<endl;
      assert(!a[i]);
   }
}
int main(int argc,char **argv){
   assert(argc==2);
   p=atoi(argv[1]);
   assert(prime(p)&&p>=5&&p<60);
   Eq f(0),g(-1);
   int n=max(f.limit(),g.limit());
   cout<<"p="<<p<<" degree of H through "<<p*n<<endl;
   assert(n<=2200000);
   auto K=cube(p*n);
   timing("K");
   for(int t:{0,-1}){
      const Eq& u=t==0?f:g;
      auto y=section(K,t);
      timing("section");
      identity(u,y);
      cout<<"tau="<<t<<" h="<<u.h<<" d="<<u.d<<" B="<<u.limit()
          <<" derivative="<<u.a[1][0]<<" matched."<<endl;
      timing("identity");
   }
}
