// C++17. Exact field arithmetic. See sixth.pdf.
#include <cassert>
#include <iostream>
#include <vector>
#include <cstdlib>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using Z = long long;
using std::vector;
bool prime(int p){
    for(int i=2;i*i<=p;++i) if(p%i==0)return false;
    return p>1;
}
void test(int p) {
    assert(5<=p && p<=2500);
    vector<Z> sq(2*p+1), inv(p), g(p+1), a(p+1), b(p+1);
    inv[1]=1;
    for(int i=2;i<p;i++)inv[i]=p-p/i*inv[p%i]%p;
    for(int i=0;i<=2*p;i++)sq[i]=Z(i)*i%p;
    // a_l=g_l/(l-1)! for l<=p. g_{p+1} uses Pascal entries (-1)^(i-1).
    a[1]=1;
    for(int n=2;n<=p;n++){
        Z s=0;
        for(int i=1;i<n;++i){
            int d=2*i-n;
            s+=a[i]*a[n-i]*((i*(n-i)+2*d*d)%p);
        }
        a[n]=(p-2*n*(s%p)*inv[n-1]%p)%p;
    }
    Z gamma=0,fac=1;
    for(int i=1;i<=p;i++){g[i]=fac*a[i]%p;fac=fac*i%p;}
    for(int i=1;i<=p;i++){
        int d=2*i-p-1;
        gamma+=(i%2?1:-1)*g[i]*g[p+1-i]*((i*(p+1-i)+2*d*d)%p);
    }
    gamma=(2*p-2*(gamma%p))%p;
    for(int i=0;i<=p;i++)b[i]=a[i]*sq[i]%p;
    vector<Z> x(p),y(p),u(p),z(p),lam(p);
    for(int i=1;i<p;i++)x[i]=a[i]*sq[i]*sq[i]%p;
    for(int r=1;r<p;r++){
        u[r]=x[r];
        for(int j=r;j<p;j++)y[j]=4*j*x[j]%p;
        for(int m=p-1;m>r;--m){
            Z c=(m-r)*x[m], q=2*sq[m]+p;
            for(int l=1;l<=m-r;++l)c+=y[m-l]*(q*a[l]-b[l]);
            x[m]=c%p;
        }
    }
    // Resonances at the p eigenvalues, including those with L_j=0.
    for(int j=0;j<p;j++){
        z[0]=4*j%p;
        for(int d=1;d<=p;d++){
            Z c=0,q=2*sq[j+d]+p;
            for(int l=1;l<=d;l++)c+=z[d-l]*(q*a[l]-b[l]);
            if(d==p)lam[j]=(j*gamma+p-c%p)%p;
            else z[d]=(4*(j+d)*inv[d])%p*(p-c%p)%p;
        }
    }
    assert(lam[0]==0 && lam[p-1]==0 && u[p-1]==0);
    vector<Z> tmp=lam;
    int degree=-1,lead=0;
    for(int s=1;s<=p-1;s++){
        Z total=0;
        for(int i=0;i<p;i++)total+=tmp[i];
        if(total%p){degree=p-s;lead=p-total%p;break;}
        for(int i=0;i<p;i++)tmp[i]=tmp[i]*i%p;
    }
    assert(degree<=p-(p+1)/3);
    std::cout<<p<<" "<<gamma<<" "<<degree<<" "<<lead;
    for(int j=1;j<p-1;j++) if(!u[j]) std::cout<<" "<<j;
    std::cout<<" |";
    for(int j=1;j<p-1;j++) if(!lam[j]) std::cout<<" "<<j;
    std::cout<<std::endl;
}
int main(int argc,char**argv){
    int lo=argc>1?std::atoi(argv[1]):5, hi=argc>2?std::atoi(argv[2]):2500;
    if(lo<5 || hi>2500 || lo>hi)return 1;
    for(int i=lo;i<=hi;i++) if(prime(i)) test(i);
}
