// Quadratic verification of the highest permitted coefficient of lambda_p.
// Use: c++ -O3 -std=c++17 lead.cpp -o lead && ./lead 25000
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using Z=long long;
bool prime(int p){
    for(int i=2;i*i<=p;++i)if(p%i==0)return false;
    return p>1;
}
void test(int p){
    int m=(p+1)/3, r=(p%3==1?m:m-1), k=p-r;
    vector<Z> a(k+2),inv(k+2),b(k+2),sil(k+2),sll(k+2);
    inv[1]=1;
    for(int i=2;i<=k;i++)inv[i]=p-p/i*inv[p%i]%p;
    // a[n]=[z^n]G. sil and sll denote its first two Euler derivatives.
    a[1]=b[0]=1;sil[1]=sll[1]=1;
    for(int n=2;n<=k+1;n++){
        Z s=0,t=0;
        for(int i=1;i<n;i++){
            s+=a[i]*sll[n-i];
            t+=sil[i]*sil[n-i];
        }
        a[n]=(p-2*n*((4*s-3*t)%p)*inv[n-1]%p)%p;
        sil[n]=n*a[n]%p;sll[n]=n*sil[n]%p;
    }
    // b[n]=[z^n](G/z)^r by logarithmic differentiation.
    for(int n=1;n<=k;n++){
        Z s=0,t=0;
        for(int i=1;i<=n;i++){
            s+=a[i+1]*b[n-i];
            t+=sil[i+1]*b[n-i];
        }
        b[n]=(p+((r+1)*((t-s)%p)-n*(s%p))*inv[n]%p)%p;
    }
    Z res=0;
    if(m==r)res=(p-b[k]*inv[m]%p)%p;
    else{
        Z s=0;
        for(int i=1;i<=k;i++)s+=sll[i]*b[k-i];
        res=(p-b[k]+16*(s%p)*inv[3])%p;
    }
    for(int i=0;i<r;i++)res=res*8%p;
    cout<<p<<" "<<res<<"\n";
}
int main(int argc,char**argv){
 int range=argc == 2 ? atoi(argv[1]) : 25000;
 if(range<6 || range>25000)return 1;
 for(int p=5;p<range;p+=2)if(prime(p))test(p);
}
