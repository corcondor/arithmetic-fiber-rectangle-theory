// Independent resonance check from the Newton trajectory. C++17.
#ifdef NDEBUG
#error Keep assertions enabled
#endif
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
using I=long long;
int p;
int red(I x){x%=p;return int(x<0?x+p:x);}
bool prime(int n){
    for(int i=2;i*i<=n;++i) if(n%i==0)return false;
    return n>1;
}
int power(int a,int n){
    int b=1;
    while(n){
        if(n%2)b=red(I(a)*b);
        a=red(I(a)*a);n/=2;
    }
    return b;
}
struct Orbit {
    int N;
    vector<int>a,d;
    Orbit(int n):N(n),a(n+1),d(n+1){
        a[0]=1;
        for(int j=1;j<=N;++j){
            I z=0;
            for(int i=1;i<j;++i)z+=I(a[i])*a[j-i];
            a[j]=red(-I(j)*(2*j-1)*a[j-1]-z);
        }
        for(int i=1;i<p;++i)d[i]=power(i,p-2);
        for(int i=p;i<=N;++i)d[i]=d[i-p];
    }
    void evaluate(int r,bool forced) const {
        const int f=red(2LL*r*r*(r+1));
        assert(f&&r>=1&&r<=p-2);
        vector<int> J(N+1),u(N+1),v(N+1);
        int tested=0;
        u[0]=r;
        // u_i=(i+r)y_i, v_i=i y_i in the notation of curvature.md.
        for(int n=1;n<=N;++n){
            I ju=0,jc=0,vc=0;
            for(int i=0;i<n;++i){
                ju+=I(a[n-i-1])*u[i];
                jc+=I(a[n-i])*J[i];
                vc+=I(a[n-i])*v[i];
            }
            J[n]=red(2LL*(n+r)*red(ju)-jc);
            int h=red(I(n+r)*J[n]+vc);
            if(n%p==0){
                ++tested;
                if(h){
                    assert(!forced||tested>1);
                    if(tested>1)cout<<p<<' '<<r<<' '<<tested<<' '<<h<<' '<<red(I(h)*power(f,p-2))<<'\n';
                    return;
                }
            }else{
                int y=red(-I(h)*d[n]);
                u[n]=red(I(n+r)*y);
                v[n]=red(I(n)*y);
            }
        }
        assert((p==5&&r==3)||(p==7&&r==1));
        assert(tested==(5*(p+2)*(p+3)-6)/12);
        cout<<p<<' '<<r<<" inf 0 0\n";
    }
};
int main(){
    cout<<"p r k v_kp delta_k (only k>1 printed)\n";
    int count=0;
    for(p=5;p<=127;++p)if(prime(p)){
        int B=(5*(p+2)*(p+3)-6)/12;
        Orbit a(p*(p<=7?B:4));
        for(int r=1;r<=p-2;++r){a.evaluate(r,false);++count;}
    }
    cout<<"small pairs "<<count<<"\n";
    for(auto hit:vector<pair<int,int>>{{509,56},{9043,1},{11423,15},{19543,15},{26489,20}}){
        p=hit.first; assert(prime(p)&&p<32000);
        Orbit(p*(p==509?3:2)).evaluate(hit.second,true);
    }
}
