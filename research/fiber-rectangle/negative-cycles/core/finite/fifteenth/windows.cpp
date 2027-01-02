// Meet-in-the-middle certificate. C++17, no external library.
// Input is a list of unsigned 64-bit floor weights from integer.py with an offset and a width.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using U=std::uint64_t;
struct Point{
    U x,mask;
    bool operator<(Point y)const{return x<y.x;}
};
static std::vector<Point> subsets(const std::vector<U>& w,int a,int b,U start){
    std::vector<Point> v(U(1)<<(b-a)); v[0]={start,0};
    for(int i=a;i<b;++i){
        U h=U(1)<<(i-a);
        for(U j=0;j<h;++j)v[j+h]={v[j].x+w[i],v[j].mask|(U(1)<<i)};
    }
    std::sort(v.begin(),v.end());
    return v;
}
int main(){
    U start,width;
    std::vector<U> w(54);
    std::cin>>start>>width;
    for(U& y:w)std::cin>>y;
    assert(std::cin&&width<(U(1)<<48));
    auto A=subsets(w,0,24,start), B=subsets(w,24,48,0), C=subsets(w,48,54,0);
    for(Point c:C){
        auto mid=std::upper_bound(A.begin(),A.end(),Point{-c.x,0});
        U j=0;
        auto test=[&](Point a){
            U target=-c.x-a.x;
            while(j<B.size()&&B[j].x<target)++j;
            for(U i=j;i<B.size()&&B[i].x-target<=width;++i)
                std::cout<<(a.mask|B[i].mask|c.mask)<<'\n';
            if(target+width<target)
                for(U i=0;i<j&&B[i].x<=target+width;++i)
                    std::cout<<(a.mask|B[i].mask|c.mask)<<'\n';
        };
        for(auto i=mid;i!=A.begin();)test(*--i);
        for(auto i=A.end();i!=mid;)test(*--i);
    }
    return 0;
}
