// Standalone supplement to cartier.cpp for p=29. Reuse its tested routines.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <gmpxx.h>
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
namespace certificate23 {
#include "cartier.cpp"
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
using namespace certificate23;
using namespace std;
// For p=29 the one full-length product F*F^2 needs splitting in two.
vec cube29(int n){
    vec f(n),k(n),g(n);f[0]=1;
    FF(0,n,f,g,k);
    int m=n/2;
    vec K(n);
    accumulate(K,0,n,f,0,m,k,n);
    accumulate(K,m,n,f,m,n-m,k,n-m);
    return K;
}
int main(){
    static_assert(sizeof(int)==4);
    p=29;
    int size=(p+2)*(p+3)*(6*139+16*162)/12;
    auto K=cube29(p*size);
    for(int t:{0,-1}){
        ifstream f("section29t"+to_string(-t)+".txt");
        int h,d,n;
        f>>h>>d>>n;
        assert(f&&h==140&&d==163&&n==(t==0?98:114));
        Row b(n+1);
        for(int& x:b){f>>x;assert(f&&x>=0&&x<p);}
        Poly P(h,d);
        for(Row& row:P.a)for(int& x:row){f>>x;assert(f&&x>=0&&x<p);}
        string junk;assert(!(f>>junk));
        cout<<"p="<<p<<", t="<<t<<endl;
        verify_equation(P,section(K,t));
        test_states(P,b,t==0?3080:3224,t==0?36:35);
    }
}
