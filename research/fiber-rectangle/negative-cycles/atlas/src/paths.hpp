#pragma once
#include "switch.hpp"
// Signed paths in the N-vertex parent. Both orientations are counted.
// P[k][s][t] sums paths from s to t with k-1 vertices, for closing through the added vertex.
// C[k] sums the parent's k-cycles without orientation.
template<int N> struct Paths {
    int P[N+2][N][N]={};
    I C[N+2]={};
    void compute(const Graph<N>& g){
        alignas(64) int D[1<<(N-1)][N]; // mask uses vertices excluding s
        for(int s=0;s<N;s++){
            const int front=(1<<s)-1;
            for(int m=1;m<(1<<(N-1));m++){
                const int q=(m&front)|((m&~front)<<1);
                int k=pc(m)+2;
                for(int b=q;b;b&=b-1){
                    int v=low(b),others=q^(1<<v);
                    int r=m^(1<<(v-(v>s)));
                    int a=0;
                    if(!others)a=g.s(s,v);
                    else for(int z=others;z;z&=z-1){
                        int u=low(z);
                        a+=D[r][u]*g.s(u,v);
                    }
                    D[m][v]=a;
                    P[k][s][v]+=a;
                    if(!(m&front)&&k>3)C[k-1]+=a*g.s(s,v);
                }
            }
        }
        for(int i=3;i<=N;i++){assert((C[i]&1)==0);C[i]/=2;}
    }
    array<int,N-1> ncv(int y) const{
        array<int,N-1> ret;
        I tot=(N+1)*N;
        for(int k=3;k<=N+1;k++){
            tot*=N+2-k;
            I z=C[k];
            for(int s=0;s<N;s++)for(int t=s+1;t<N;t++)z+=P[k][s][t]*(1-2*(((y>>s)^(y>>t))&1));
            auto b=(tot/(2*k)-z)/2;assert(b>=0&&b<2147483647);ret[k-3]=int(b);
        }
        return ret;
    }
};
// Single-graph evaluation, no new vertex.
template<int N> array<int,N-2> direct_graph(const Graph<N>& g){
    I cyc[N+1]={};
    for(int s=0;s<N-2;s++){
        int D[1<<(N-1)][N];
        for(int m=1;m<(1<<(N-s-1));m++){
            int k=pc(m)+1;
            int q=m<<(s+1);
            for(int b=q;b;b&=b-1){
                int t=low(b),others=q^(1<<t);
                int r=others>>(s+1);
                int a=0;
                if(!others)a=g.s(s,t);
                else for(int z=others;z;z&=z-1){int u=low(z);a+=D[r][u]*g.s(u,t);}
                D[m][t]=a;
                if(k>=3)cyc[k]+=a*g.s(s,t);
            }
        }
    }
    array<int,N-2> ret;
    I tot=N*(N-1);
    for(int k=3;k<=N;k++){
        tot*=N+1-k;
        auto b=(tot/(2*k)-cyc[k]/2)/2;assert(b>=0&&b<2147483647);
        ret[k-3]=int(b);
    }
    return ret;
}
template<int N> array<int,N-2> direct(U v){return direct_graph<N>(Graph<N>(v));}
template<class Vec> void print_vec(Vec const&v,ostream &o=cout){for(auto x:v)o<<" "<<x;}
