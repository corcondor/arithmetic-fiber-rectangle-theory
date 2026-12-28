// Count only the classes with a distinct reflection partner in K(4,n).
// g++ -O3 -std=c++17 reflect.cpp -o reflect
// ./reflect 512 > reflect.txt
// No table of complete negative-cycle vectors or pairwise search is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif

struct Part {
    int key; // S(t)-3a, with a the sum of the normalized part.
    uint16_t size;
    uint16_t kind; // number of distinct squared coordinates minus one
};
using I=std::int64_t;
using Row=std::array<int,3>;
constexpr int alignments[3][3]={{1,1,1},{1,2,3},{1,3,6}};

int main(int argc,char **argv){
    assert(argc==2);
    const int n=std::stoi(argv[1]);
    assert(n>=5&&n<=1024);
    std::vector<Part> shapes;
    shapes.reserve(size_t(n+6)*(n+6)*(n+6)/36);
    for(int a=0;a<=n-4;a++)for(int k=0;3*k<=a;k++)
        for(int j=k;2*j<=a-k;j++){
            int i=a-j-k;
            int x=i+j-k,y=i-j+k,z=i-j-k;
            int s=x*x+y*y+z*z;
            assert(s==4*(i*i+j*j+k*k)-a*a);
            assert(x*x>=y*y&&y*y>=z*z);
            int d=(x*x!=y*y)+(y*y!=z*z);
            shapes.push_back({s-3*a,uint16_t(a),uint16_t(d)});
        }
    std::sort(shapes.begin(),shapes.end(),[](Part a,Part b){return a.key<b.key;});
    // All r=S(u)-6b satisfy r=b(2-b) modulo 4 and r>=-27.
    // Split by b mod 4.  Store only entries with the correct parity.
    const int L=10, R=3*n*n/4+L+4;
    std::vector<Row> hist(size_t(R)*4);
    auto at=[&](int r,int b)->Row& {
        assert(((r-(b&1))%4)==0);
        int index=(r-(b&1))/4+L;
        assert(0<=index&&index<R);
        return hist[4*index+(b&3)];
    };
    std::vector<I> w(n+1);
    for(auto p:shapes){
        int a=p.size,s=p.key+3*a,d=p.kind;
        for(int rem:{1,2*(a&1)}){
            // a+b<=h. Here h is the minimum total of the two normalized
            // shapes for which the reflected pair can fit, fixed points included.
            int h=a+((rem-a+4*n)&3);
            int b=(h-a)&3;
            for(;h<=n-4;h+=4){
                int r=s-3*h;
                if(r < -27)break; // S(u)>=b*b/3
                auto &c=at(r,b);
                I add=I(c[0])+I(c[1])*alignments[d][1]+I(c[2])*alignments[d][2];
                w[h]+=2*add;
            }
        }
        // A shape paired with itself gives two non-self-inverse orientations
        // precisely when its three squared coordinates are all different.
        if(d==2&&2*a<=n-4)w[2*a]+=2;
        at(s-6*a,a)[d]++;
    }
    std::cout<<"n reflected new_weight\n";
    for(int t=5;t<=n;t++){
        I ans=0;
        for(int h=t-4;h>=0;h-=4)ans+=w[h]*((t-h+4)/8);
        assert(ans%2==0&&(t%4!=3||!ans));
        std::cout<<t<<' '<<ans<<' '<<w[t-4]<<'\n';
    }
    std::cout<<"PASS\n";
}
