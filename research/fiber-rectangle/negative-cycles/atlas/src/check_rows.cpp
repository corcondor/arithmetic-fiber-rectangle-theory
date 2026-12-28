// Cross-check accelerated row tests against the scalar program.
#include "row13.hpp"
using namespace Tree;
using namespace Tree::Full;
int main(){
#ifdef __AVX2__
    cout<<"AVX2\n";
#else
    cout<<"scalar\n";
#endif
    auto P=parents11();
    int trials=0,sampled=0;
    for(int j=0;j<(int)P.size();j++){
        if(j>=64&&mix(j+767)%80)continue;
        Graph<11> g(P[j]);int x=g.b3();
        check_expansion(g,x,0,110);
        Row q[1024];int Q=fast_expand(g,x,0,110,q);
        for(int r=0;r<4;r++){
            int a=Q?q[mix(9876+127*j+r)%Q].r>>1:int(mix(4321+58*j+r)&1023);
            U bits=P[j]|(U(a)<<45);
            Graph<12> h(bits);
            int b=h.b3();
            check_expansion(h,b,0,143);
            int H=110+int(mix(j+8678+r)%34),L=H-int(mix(j+r)%23);
            check_expansion(h,b,L,H);trials+=2;
        }
        sampled++;
    }
    for(int i=0;i<50;i++){
        U v=i==0?0:i==1?(1ULL<<55)-1:mix(i*199);
        Graph<12> g(v);
        check_expansion(g,g.b3(),0,143);
        check_expansion(g,g.b3(),0,286);trials+=2;
    }
    cout<<"11->12: "<<sampled<<" tests, 12->13: "<<trials<<" tests. All row sets agree."<<endl;
}
