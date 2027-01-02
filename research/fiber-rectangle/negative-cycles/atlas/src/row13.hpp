// Exact additional tie rule and optional AVX2 acceleration of row tests.
// Included only by the second K_13 census. No AVX2 dependency for scalar builds.
#pragma once
#include "reduce13.hpp"
#ifdef __AVX2__
#include <immintrin.h>
#endif
namespace Tree {
namespace Full {
struct RootKey{
    U hist=0,moment=0,neighbors=0,triangles=0;
    bool operator<(const RootKey& b)const{
        if(hist!=b.hist)return hist<b.hist;
        if(moment!=b.moment)return moment<b.moment;
        if(neighbors!=b.neighbors)return neighbors<b.neighbors;
        return triangles<b.triangles;
    }
};
// Additional tie-breaks are isomorphism invariants of a rooted two-graph.
// Only evaluate them if all cheaper comparisons are tied.
template<int N>
inline bool take_tie(const Graph<N>& g,int r,int t,bool stronger){
    int count[N],deg[N+1],A[N+1];
    deg[N]=t;A[N]=r;
    U key=0;
    int tied=0;
    for(int i=0;i<N;i++){
        A[i]=g.a[i]|((r>>i&1)<<N);
        int q=pc(g.a[i]^r);
        if(r>>i&1)q=N-q;
        count[i]=q;deg[i]=g.d[i]+q;
        tied|=(deg[i]==t)<<i;
        key+=U(1)<<(4*q);
    }
    U moment=0;
    for(int j=0;j<N;j++)moment+=U(count[j])*deg[j];
    auto extra=[&](int i)->RootKey{
        RootKey h;
        U col[N+1];
        for(int j=0;j<=N;j++)if(j!=i){
            int a=pc(A[i]^A[j]);
            if(A[i]>>j&1)a=N+1-a;
            col[j]=mix(128*deg[j]+a+131);
            h.neighbors+=col[j];
        }
        for(int j=0;j<=N;j++)if(j!=i)
            for(int k=0;k<j;k++)if(k!=i&&(((A[i]>>j)^(A[i]>>k)^(A[j]>>k))&1))
                h.triangles+=col[j]*col[k];
        return h;
    };
    bool done=false;
    RootKey mine;
    for(int z=tied;z;z&=z-1){
        int i=low(z);
        U h=0,p=0;
        for(int j=0;j<=N;j++)if(j!=i){
            int a=pc(A[i]^A[j]);
            if(A[i]>>j&1)a=N+1-a;
            h+=U(1)<<(4*a);p+=U(a)*deg[j];
        }
        if(h>key||(h==key&&p>moment))return false;
        if(h==key&&p==moment&&stronger){
            if(!done){mine=extra(N);done=true;}
            if(mine<extra(i))return false;
        }
    }
    return true;
}
#ifdef __AVX2__
template<int N>
struct alignas(64) Degrees{
    alignas(32) unsigned char tab[N][1<<(N-1)][32];
    Degrees(){
        for(int i=0;i<N;i++)
            for(int z=0;z<(1<<(N-1));z++)for(int a=0;a<32;a++){
                int v=(z^a)<<1;
                tab[i][z][a]=(v>>i&1)?N-pc(v):pc(v);
            }
    }
};
template<int N> inline const Degrees<N> DT;
template<int N, int i=0>
inline void accumulate_rows(const Graph<N>& g,int base,__m256i& total,__m256i& mx){
    if constexpr(i<N){
        auto ptr=&DT<N>.tab[i][(g.a[i]>>1)^base][0];
        __m256i d=_mm256_load_si256((const __m256i*)ptr);
        total=_mm256_add_epi8(total,d);
        mx=_mm256_max_epu8(mx,_mm256_add_epi8(d,_mm256_set1_epi8((char)g.d[i])));
        accumulate_rows<N,i+1>(g,base,total,mx);
    }
}
#endif
template<int N>
int fast_expand(const Graph<N>& g,int b,int L,int H,Row* rows,bool stronger=true){
    static_assert(N==11||N==12);
    int mxp=*max_element(g.d,g.d+N);
    if(b+mxp>H||(N+1)*b>(N-2)*H||b+N*(N-1)/2<L)return 0;
    int count=0;
#ifdef __AVX2__
    __m256i lo=_mm256_set1_epi8((char)(2*max(0,L-b)));
    __m256i hi=_mm256_set1_epi8((char)min(2*(H-b),N*(N-1)));
    for(int m=0;m<(1<<(N-1));m+=32){
        __m256i total=_mm256_setzero_si256(),mx=_mm256_setzero_si256();
        accumulate_rows<N>(g,m,total,mx);
        mx=_mm256_add_epi8(mx,mx);
        __m256i goal=_mm256_max_epu8(mx,lo);
        __m256i ok=_mm256_and_si256(_mm256_cmpeq_epi8(total,_mm256_max_epu8(goal,total)),
                                     _mm256_cmpeq_epi8(total,_mm256_min_epu8(total,hi)));
        uint32_t keep=_mm256_movemask_epi8(ok);
        if(!keep)continue;
        uint32_t ties=_mm256_movemask_epi8(_mm256_cmpeq_epi8(total,mx));
        alignas(32) unsigned char values[32];
        _mm256_store_si256((__m256i*)values,total);
        while(keep){
            int k=__builtin_ctz(keep),r=(m+k)<<1,t=values[k]/2;
            if(!(ties>>k&1)||take_tie(g,r,t,stronger))rows[count++]={r,t+b};
            keep&=keep-1;
        }
    }
#else
    const int n=expand(g,b,L,H,rows);
    for(int i=0;i<n;i++)if(!stronger||take_tie(g,rows[i].r,rows[i].t-b,true))rows[count++]=rows[i];
#endif
    return count;
}
template<int N>
void check_expansion(const Graph<N>& g,int b,int L,int H){
    Row a[1<<(N-1)],q[1<<(N-1)];
    int x=expand(g,b,L,H,a),y=fast_expand(g,b,L,H,q,false);
    assert(x==y);
    for(int i=0;i<x;i++)assert(a[i].r==q[i].r&&a[i].t==q[i].t);
    int m=0;
    for(int i=0;i<x;i++)if(take_tie(g,a[i].r,a[i].t-b,true))a[m++]=a[i];
    y=fast_expand(g,b,L,H,q,true);assert(y==m);
    for(int i=0;i<m;i++)assert(a[i].r==q[i].r&&a[i].t==q[i].t);
}
}}
