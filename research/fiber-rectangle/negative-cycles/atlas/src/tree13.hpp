#pragma once
#include "paths.hpp"
#include <atomic>
#include <memory>
#include <set>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace Tree {
inline U mix(U x){
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}
struct Row { int r,t; };
template<int N> int expand(const Graph<N>& g,int b,int minb,int maxb,Row* rows){
    int mxp=0;
    for(int z:g.d)mxp=max(mxp,z);
    if(b+mxp>maxb||(N+1)*b>(N-2)*maxb)return 0;
    int edge[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        int w=pc(g.a[i]^g.a[j]);
        edge[i][j]=(g.a[i]>>j&1)?N-w:w;
    }
    int count=0;
    for(int r=0;r<(1<<N);r+=2){
        int t=0,mx=0,adj[N],deg[N];
        for(int i=0;i<N;i++){
            int a=g.a[i]^r^(-((r>>i)&1)&((1<<N)-1));
            adj[i]=a;deg[i]=pc(a);t+=deg[i];mx=max(mx,g.d[i]+deg[i]);
        }
        t/=2;
        if(t<mx||t+b>maxb||t+b<minb)continue;
        if(t==mx){
            // Max lexicographic histogram of incident edge counts.
            U key=0;
            for(int x:deg)key+=U(1)<<(4*x);
            bool take=true;
            for(int i=0;i<N&&take;i++)if(g.d[i]+deg[i]==t){
                U other=U(1)<<(4*deg[i]);
                for(int j=0;j<N;j++)if(i!=j)
                    other+=U(1)<<(4*(edge[i][j]+(adj[i]>>j&1)));
                if(other>key)take=false;
                else if(other==key){
                    U p=0,q=0;
                    for(int j=0;j<N;j++)if(i!=j){
                        int d=g.d[j]+deg[j];
                        p+=U(deg[j])*d;
                        q+=U(edge[i][j]+(adj[i]>>j&1))*d;
                    }
                    if(q>p)take=false;
                }
            }
            if(!take)continue;
        }
        rows[count++]={r,t+b};
    }
    return count;
}
inline vector<U> parents11(){
   vector<U> v(1182004);
   ifstream in("s11.bin",ios::binary);in.read((char*)v.data(),v.size()*sizeof(U));assert(in.gcount()==I(v.size()*sizeof(U)));return v;
}
}
