// Exact checks of the two unrestricted objectives, using the existing atlas.
// Build from hamilton/ in a checkout. Requires C++17 with assertions enabled.
#include "../atlas/src/paths.hpp"
#ifdef NDEBUG
#error Build with assertions enabled
#endif
template<int N> U halfStar(bool negate){
    // The center is vertex N-1. No negative edge touches the anchor 0.
    U z=U((1<<((N-1)/2))-1)<<ix(N-1);
    if(negate)z^=(U(1)<<ix(N))-1;
    return z;
}
template<int N> void extremal(const vector<U>& v) {
    using V=array<int,N-2>;
    struct Best {
        I val=-1,count=0;
        U ex=0;
        V vec{};
        void visit(I value,U g,const V& a){
            if(value>val){val=value;count=0;ex=g;vec=a;}
            if(value==val)count++;
        }
    };
    Best ham,total;
    U prev=U(-1),mask=(U(1)<<ix(N-1))-1;
    Paths<N-1> p;
    for(size_t i=0;i<v.size();i++){
        U g=v[i],h=g&mask;
        if(h!=prev){
            p={};p.compute(Graph<N-1>(h));prev=h;
        }
        const V a=p.ncv(int(g>>ix(N-1))<<1);
        if(i%19001==0||N<=8){
            assert(a==direct<N>(g));
            assert(a[0]==Graph<N>(g).b3());
        }
        total.visit(accumulate(a.begin(),a.end(),I(0)),g,a);
        ham.visit(a.back(),g,a);
    }
    auto neg=(U(1)<<ix(N))-1;
    U test=(N%2?neg:halfStar<N>(true));
    V b=direct<N>(test);
    V a=direct<N>(halfStar<N>(false));
    cout<<"n "<<N<<" classes "<<v.size()<<endl;
    auto report=[&](const char *label,Best b,I expected){
        assert(b.vec==direct<N>(b.ex));
        cout<<label<<" maximum "<<b.val<<" attain "<<b.count
            <<" predicted "<<expected<<" ex "<<b.ex<<" ncv";
        print_vec(b.vec);cout<<endl;
    };
    report("all",total,accumulate(b.begin(),b.end(),I(0)));
    if constexpr (N%2==0)report("tours",ham,a.back());
}
int main(){
    auto v=parents(3);
    extremal<3>(v);
    v=grow<4>(v,3);extremal<4>(v);
    v=grow<5>(v,7);extremal<5>(v);
    v=grow<6>(v,16);extremal<6>(v);
    v=grow<7>(v,54);extremal<7>(v);
    v=grow<8>(v,243);extremal<8>(v);
    v=grow<9>(v,2038);extremal<9>(v);
    v=grow<10>(v,33120);extremal<10>(v);
    v=grow<11>(v,1182004);extremal<11>(v);
    cerr<<"seconds "<<sec()<<endl;
}
