// Usage: profile13 [threads=4 [divisor=1 [mode=0 [lo=0 [hi=143]]]]]
// mode=0 counts only, mode=1 also checks the polynomial signature sum.
#include "stream13.hpp"
using namespace Tree;
using namespace Tree::Full;
int main(int argc,char**argv){
    int threads=argc>1?atoi(argv[1]):4,step=argc>2?atoi(argv[2]):1;
    int mode=argc>3?atoi(argv[3]):0,L=argc>4?atoi(argv[4]):0,H=argc>5?atoi(argv[5]):143;
    auto par=parents11();auto sink=[](int,U,U,int){};
    cout<<"divisor "<<step<<", mode "<<mode<<endl;
    auto r=mode?scan<true>(par,L,H,threads,step,sink):scan<false>(par,L,H,threads,step,sink);
    r.report(L,H);
    if(step==1&&L==0&&H==143){
        assert(r.classes>=12886193064ULL);
        cout<<"weighted excess "<<r.classes-12886193064ULL<<endl;
    }
}
