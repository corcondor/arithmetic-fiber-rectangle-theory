// Exact circular window search. Build with GCC or Clang and C++17.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using U = std::uint64_t;
using W = __int128;
using std::vector;
struct Entry { U x; unsigned id; };
vector<Entry> make(const vector<vector<U>>& t, int group) {
    size_t size=1;
    for(int i=group;i<48;i+=2)size*=t[i].size();
    assert(size < (U(1)<<30));
    vector<Entry> a; a.reserve(size); a.push_back({0,0});
    for(int i=group;i<48;i+=2) {
        size_t n=a.size();
        assert(t[i][0]==0);
        for(size_t r=1;r<t[i].size();++r)
            for(size_t j=0;j<n;++j)
                a.push_back({a[j].x+t[i][r],unsigned(j+n*r)});
    }
    assert(a.size()==size);
    std::sort(a.begin(),a.end(),[](Entry x,Entry y){
        return x.x!=y.x ? x.x<y.x : x.id<y.id;
    });
    return a;
}
int main() {
    vector<vector<U>> t(50);
    U bound; std::cin>>bound;
    assert(bound<(U(1)<<62));
    for(auto& a:t){
        int r; std::cin>>r; assert(r==2||r==3);
        a.resize(r);
        for(auto& x:a)std::cin>>x;
    }
    assert(std::cin);
    auto left=make(t,0),right=make(t,1);
    W M=W(1)<<64;
    // Adding 50 before reducing makes the target interval start at zero.
    for(unsigned i=0;i<t[48].size();i++)for(unsigned j=0;j<t[49].size();j++){
        U shift=t[48][i]+t[49][j]+50;
        for(int q=0;q<=2;++q){
            W lo=q*M-shift,hi=lo+bound+50;
            if(hi<0 || lo>2*(M-1))continue;
            size_t a=0,b=0;
            for(auto x=left.rbegin();x!=left.rend();++x){
                W s=lo-x->x,h=hi-x->x;
                while(a<right.size() && W(right[a].x)<s)++a;
                if(b<a)b=a;
                while(b<right.size() && W(right[b].x)<=h)++b;
                for(size_t k=a;k<b;++k)
                    std::cout<<x->id<<" "<<right[k].id<<" "<<i<<" "<<j<<"\n";
            }
        }
    }
    std::cout<<"END\n";
}
