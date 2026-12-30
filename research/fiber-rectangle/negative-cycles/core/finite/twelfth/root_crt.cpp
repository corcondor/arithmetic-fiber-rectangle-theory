// Meet-in-the-middle certificate. C++17, no external library.
// Input is a list of unsigned 64-bit floor weights from root_crt.py.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using U=std::uint64_t;
using V=std::vector<U>;

static V subset(const V& w, int a, int b, U seed){
    V v(std::size_t(1)<<(b-a));
    v[0]=seed;
    for(int i=a;i<b;i++){
        auto h=std::size_t(1)<<(i-a);
        for(std::size_t j=0;j<h;j++)v[h+j]=v[j]+w[i];
    }
    std::sort(v.begin(),v.end());
    return v;
}

// Test the closest residues immediately before and after each target.
// Every addition and subtraction here is unsigned, hence modulo 2^64.
int main(){
    int n;
    U offset;
    std::cin>>n>>offset;
    assert(48<=n&&n<=56);
    V w(n);
    for(auto& a:w)std::cin>>a;
    assert(std::cin);
    auto A=subset(w,0,24,offset), B=subset(w,24,48,0), C=subset(w,48,n,0);
    U lo=~U(0),hi=0;
    for(U c:C){
        // Traverse A in decreasing order, so -c-a increases cyclically.
        auto split=std::upper_bound(A.begin(),A.end(),-c);
        std::size_t j=0;
        auto check=[&](U a){
            U target=-c-a;
            while(j<B.size()&&B[j]<target)j++;
            U x=B[j==B.size()?0:j]-target;
            U y=B[j?j-1:B.size()-1]-target;
            if(x<lo)lo=x;
            if(y>hi)hi=y;
        };
        for(auto i=split;i!=A.begin();)check(*--i);
        for(auto i=A.end();i!=split;)check(*--i);
    }
    std::cout<<lo<<" "<<hi<<"\n";
}
