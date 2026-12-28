// Same-parent extension sieve for n=14. Each order-13 switching class
// is reached by a canonical sequence of maximum triangle degree deletions.
// The test frequency parameter never skips a row, only entire root indices.
// g++ -O3 -march=native -std=c++17 -fopenmp card14.cpp -o card14
// ./card14 threads [divisor [range_begin range_end]]
// For a full search cover [0,divisor) by disjoint intervals.
#include "stream13.hpp"
#define NCV_CARDS_LIBRARY
#include "check_cards.cpp"
#include <cstring>
#include <tuple>
#include <iomanip>
using Tree::Full::worker;
using Tree::mix;
struct Sieve{
    U roots=0,p13=0,active=0,raw=0,valid=0,ties=0,twins=0,hard=0,auto13=0,deep=0,iso=0,dp=0;
    U kinds[16]{};
    void add(const Sieve& t){
        roots+=t.roots;p13+=t.p13;active+=t.active;raw+=t.raw;valid+=t.valid;
        ties+=t.ties;twins+=t.twins;hard+=t.hard;auto13+=t.auto13;deep+=t.deep;
        iso+=t.iso;dp+=t.dp;
        for(int k=0;k<16;k++)kinds[k]+=t.kinds[k];
    }
    void print()const{
        cout<<"roots "<<roots<<" parents "<<p13<<" active "<<active<<" raw "<<raw<<" valid "<<valid
            <<" ties "<<ties<<" twins "<<twins<<" hard "<<hard<<" auto13 "<<auto13
            <<" deep "<<deep<<" iso14 "<<iso<<" dp "<<dp<<endl;
        for(int i=0;i<16;i++)if(kinds[i])cout<<"first "<<i<<" pairs "<<kinds[i]<<endl;
        assert(ties==twins+hard&&deep+auto13<=hard&&accumulate(kinds,kinds+16,U(0))+iso==deep);
    }
};
constexpr int N=13,ALL=8191;
using H=Graph<N>;
static unsigned char akey[128],bkey[128],qkey[32];
void init(){
    for(int i=0;i<128;i++){
        akey[i]=mix(i+34);
        bkey[i]=mix(i+936);
    }
    for(int i=0;i<32;i++)qkey[i]=(i%16)*(i%16);
}
static inline void extend(const Graph<12>& g,H& h,int v){
    int sum=0;
    for(int i=0;i<12;i++){
        int a=pc(g.a[i]^v);
        if(v>>i&1)a=12-a;
        sum+=a;
        h.a[i]=g.a[i]|(((v>>i)&1)<<12);
        h.d[i]=g.d[i]+a;
    }
    h.a[12]=v;h.d[12]=sum/2;
}
inline int inc(const H& h,int r,int i){
    int a=pc(h.a[i]^r);
    return r>>i&1?13-a:a;
}
inline uint32_t scalar(const H& h,int r,int& sum,int& highest){
    int u=0,v=0,t=0;
    sum=highest=0;
    for(int i=0;i<13;i++){
        int a=inc(h,r,i),d=h.d[i]+a;
        sum+=a;highest=max(highest,2*d);
        u+=akey[d];v+=bkey[d];t+=a*a;
    }
    return (u&255)|((v&255)<<8)|((t&255)<<16)|(uint32_t(sum)<<24);
}
struct Map13{
    // Tiny tables for permuting masks; they also switch to restore vertex 0.
    uint16_t a[64],b[128];
    void init(const H& h,int* p){
        a[0]=h.a[p[0]];b[0]=0;
        for(int i=1;i<64;i++)a[i]=a[i&(i-1)]^(1<<p[low(i)]);
        for(int i=1;i<128;i++)b[i]=b[i&(i-1)]^(1<<p[6+low(i)]);
    }
    bool takes(int u,int v)const{
        int d=a[u&63]^b[u>>6]^v;
        return !d||d==ALL;
    }
};
struct Group13{
    int size=-1;
    Map13 maps[20];
    void compute(const H& h){
        size=0;
        int order[13],dom[13],p[13]{};
        for(int i=0;i<13;i++){
            int x=0;
            for(int j=0;j<13;j++)x|=(h.d[i]==h.d[j])<<j;
            order[i]=i;dom[i]=x;
        }
        sort(order,order+13,[&](int i,int j){return pc(dom[i])<pc(dom[j]);});
        auto rec=[&](auto&& self,int t,int rem)->void{
            if(t==13){
                for(int i=0;i<13;i++)if(p[i]!=i){
                    maps[size++].init(h,p);
                    return;
                }
                return;
            }
            int i=order[t];
            for(int x=rem&dom[i];x;x&=x-1){
                int j=low(x);p[i]=j;
                int k=1;
                for(;k<t;k++)if(h.tri(order[0],order[k],i)!=h.tri(p[order[0]],p[order[k]],j))break;
                if(k>=t)self(self,t+1,rem^(1<<j));
                if(size==20)return;
            }
        };
        rec(rec,0,ALL);
    }
    bool equivalent(int x,int y)const{
        for(int i=0;i<size;i++)if(maps[i].takes(x,y))return true;
        return false;
    }
};
static inline bool swap_pair(const H& h,int x,int y){
    int d=x^y;
    if(pc(d)==11)d^=ALL;
    if(pc(d)!=2)return false;
    int i=low(d),j=low(d^(1<<i)),outside=ALL^d;
    int row=(h.a[i]^h.a[j])&outside;
    return row==((((x>>i)^(x>>j))&1)?0:outside);
}
struct Tables{
    // Each hash bucket chains exactly the earlier keys, including repeats.
    static constexpr int size=4096;
    uint16_t head[size],next[size];
    uint32_t hashes[size];
    Group13 aut;
    __attribute__((noinline)) void exact(const H& h,U lo,int hi,int x,int y,Sieve& st,bool audit){
        st.ties++;
        if(swap_pair(h,x,y)){
            if(audit)assert(Test(14,{lo,hi,x}).iso(Test(14,{lo,hi,y})));
            st.twins++;
            return;
        }
        st.hard++;
        if(aut.size<0)aut.compute(h);
        if(aut.equivalent(x,y)){
            if(audit)assert(Test(14,{lo,hi,x}).iso(Test(14,{lo,hi,y})));
            st.auto13++;
            return;
        }
        int dx=0,dy=0;U fx=0,fy=0;
        for(int i=0;i<13;i++){
            int a=inc(h,x,i),b=inc(h,y,i);
            dx+=a*a;dy+=b*b;
            fx+=mix(h.d[i]+a);fy+=mix(h.d[i]+b);
        }
        if(dx!=dy||fx!=fy)return;
        st.deep++;
        Test a(14,{lo,hi,x}),b(14,{lo,hi,y});
        auto p=a.shortkey(),q=b.shortkey();
        int k=7;
        for(int i=0;i<14;i++)for(int j=3;j<k;j++)if(p[i][j-3]!=q[i][j-3])k=j;
        if(k>=7){
            if(a.iso(b)){st.iso++;return;}
            st.dp++;
            auto r=a.evaluate(),s=b.evaluate();
            a.audit(r.second,p);b.audit(s.second,q);
            k=15;
            for(int i=0;i<14;i++)for(int j=3;j<k;j++)if(r.second[i][j]!=s.second[i][j])k=j;
        }
        st.kinds[k]++;
        if(k>=11){
            #pragma omp critical
            cout<<"exception "<<k<<" code "<<lo<<" "<<hi<<" "<<x<<" "<<y<<endl;
        }
    }
    inline void enter(const H& h,U lo,int hi,int i,uint32_t w,Sieve& st,bool audit){
        int n=(w^(w>>15))&(size-1);
        unsigned x=head[n];
        for(unsigned a=x;a!=65535;a=next[a])if(hashes[a]==w)
            exact(h,lo,hi,2*a,2*i,st,audit);
        hashes[i]=w;next[i]=x;head[n]=i;
    }
    template<bool audit>
    inline void evaluate(const H& h,U lo,int hi,int b,Sieve& st){
        st.p13++;
        int maxd=*max_element(h.d,h.d+13);
        if(maxd+b>182)return;
        st.active++;
        memset(head,255,sizeof(head));aut.size=-1;
        st.raw+=4096;
#ifdef __AVX2__
        auto hi2=_mm256_set1_epi8((char)min(156,2*(182-b)));
        auto tab=_mm256_loadu_si256((const __m256i*)qkey);
        __m256i A[13],B[13],D[13];
        for(int i=0;i<13;i++){
            A[i]=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(akey+h.d[i])));
            B[i]=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(bkey+h.d[i])));
            D[i]=_mm256_set1_epi8((char)h.d[i]);
        }
        for(int m=0;m<4096;m+=32){
            auto sum=_mm256_setzero_si256(),mx=sum,u=sum,v=sum,q=sum;
            #pragma GCC unroll 13
            for(int i=0;i<13;i++){
                auto z=Tree::Full::DT<13>.tab[i][(h.a[i]>>1)^m];
                auto c=_mm256_load_si256((const __m256i*)z);
                sum=_mm256_add_epi8(sum,c);
                mx=_mm256_max_epu8(mx,_mm256_add_epi8(c,D[i]));
                u=_mm256_add_epi8(u,_mm256_shuffle_epi8(A[i],c));
                v=_mm256_add_epi8(v,_mm256_shuffle_epi8(B[i],c));
                q=_mm256_add_epi8(q,_mm256_shuffle_epi8(tab,c));
            }
            mx=_mm256_add_epi8(mx,mx);
            uint32_t keep=_mm256_movemask_epi8(_mm256_and_si256(
                _mm256_cmpeq_epi8(sum,_mm256_max_epu8(mx,sum)),
                _mm256_cmpeq_epi8(sum,_mm256_min_epu8(hi2,sum))));
            if(!keep&&!audit)continue;
            auto uv0=_mm256_unpacklo_epi8(u,v),uv1=_mm256_unpackhi_epi8(u,v);
            auto qq0=_mm256_unpacklo_epi8(q,sum),qq1=_mm256_unpackhi_epi8(q,sum);
            alignas(32) uint32_t dat[32];
            _mm256_store_si256((__m256i*)(dat+0),_mm256_unpacklo_epi16(uv0,qq0));
            _mm256_store_si256((__m256i*)(dat+8),_mm256_unpackhi_epi16(uv0,qq0));
            _mm256_store_si256((__m256i*)(dat+16),_mm256_unpacklo_epi16(uv1,qq1));
            _mm256_store_si256((__m256i*)(dat+24),_mm256_unpackhi_epi16(uv1,qq1));
            if constexpr(audit){
                for(int k=0;k<32;k++){
                    int s,d;uint32_t w=scalar(h,2*(m+k),s,d);
                    assert(w==dat[((k&15)<<1&24)+(k&3)+((k&16)>>2)]);
                    assert((s>=d&&s+2*b<=364)==bool((keep>>k)&1));
                }
            }
            st.valid+=__builtin_popcount(keep);
            for(unsigned a=keep;a;a&=a-1){
                unsigned k=__builtin_ctz(a);
                enter(h,lo,hi,m+k,dat[((k&15)<<1&24)+(k&3)+((k&16)>>2)],st,audit);
            }
        }
#else
        for(int i=0;i<4096;i++){
            int s,d;uint32_t w=scalar(h,2*i,s,d);
            if(s>=d&&s+2*b<=364){++st.valid;enter(h,lo,hi,i,w,st,audit);}
        }
#endif
    }
};
template<bool audit>
void run(int threads,unsigned mod,unsigned begin,unsigned end){
    auto par=Tree::parents11();
    vector<Sieve> ss(threads);
    vector<Tree::Full::Sweep> ws(threads);atomic<int> done(0);
    double t0=sec();
    #pragma omp parallel num_threads(threads)
    {
        Tables table;
        auto& s=ss[worker()];auto& w=ws[worker()];
        Tree::Automorphisms autom;
        #pragma omp for schedule(dynamic,1)
        for(int j=0;j<int(par.size());j++){
            unsigned shard=mix(j+714)%mod;
            if(shard<begin||shard>=end)continue;
            Graph<11> g(par[j]);int x=g.b3();
            if(12*x>990)continue;
            Tree::Row q[1024];
            int Q=Tree::Full::fast_expand(g,x,0,110,q);
            if(!Q)continue;
            bool ready=false;
            unordered_multimap<U,U> distinct;
            for(int i=0;i<Q;i++){
                U v=par[j]|(U(q[i].r>>1)<<45);int b=q[i].t;
                Graph<12> h(v);U key=h.key();bool dup=false;
                auto eq=distinct.equal_range(key);
                for(auto it=eq.first;it!=eq.second;it++)if(h.iso(Graph<12>(it->second))){dup=true;break;}
                if(dup)continue;
                distinct.emplace(key,v);w.parents++;
                Tree::Row r[2048];int m=Tree::Full::fast_expand(h,b,0,143,r);if(!m)continue;
                w.active++;
                if(!ready){ready=true;w.roots++;}
                autom.compute(h);
                if(autom.n){
                    int ct=0;for(int l=0;l<m;l++)if(autom.keep(r[l].r))r[ct++]=r[l];
                    assert(ct);m=ct;
                }
                U base=(U(j)<<21)|(U(q[i].r>>1)<<11);
                H f(0);
                for(int k=0;k<m;k++){
                    int t=r[k].t,y=r[k].r;
                    w.id_sum+=mix(base|(y>>1));w.reps++;w.classes+=1+(t<143);w.cnt[t]++;
                    extend(h,f,y);
                    if constexpr(audit)assert(f.b3()==t);
                    table.evaluate<audit>(f,v,y,t,s);
                }
            }
            s.roots++;
            int c=++done;
            if(c%500==0){
                #pragma omp critical
                {cerr<<"roots "<<c<<" seconds "<<sec()-t0<<endl;}
            }
        }
    }
    Sieve total;Tree::Full::Sweep comb;
    for(int i=0;i<threads;i++){total.add(ss[i]);comb.add(ws[i]);}
    comb.report(0,143);total.print();
    assert(total.p13==comb.reps&&total.raw==4096*total.active);
    if(begin==0&&end==mod)assert(comb.reps==6747546296ULL&&comb.id_sum==10880352786002616210ULL);
    cout<<"PASS seconds "<<sec()-t0<<endl;
}
int main(int argc,char**argv){
    assert(argc==2||argc==3||argc==5||argc==6);
    int threads=stoi(argv[1]),mod=argc>=3?stoi(argv[2]):1;
    int begin=argc>=5?stoi(argv[3]):0,end=argc>=5?stoi(argv[4]):1;
    assert(threads>=1&&threads<=24&&mod>=1&&begin>=0&&end>begin&&end<=mod);init();
    cout<<"threads "<<threads<<" mod "<<mod<<" start "<<begin<<" end "<<end<<" audit "<<(argc==6)<<endl;
    if(argc==6)run<true>(threads,mod,begin,end);
    else run<false>(threads,mod,begin,end);
}
