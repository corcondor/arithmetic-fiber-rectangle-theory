#pragma once
// Exact labelling for simple graphs up to eleven vertices.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_set>
#include <vector>
using namespace std;
using U = uint64_t;
constexpr int M = 11;
inline int count(int x){ return __builtin_popcount((unsigned)x); }
inline int bit(int x){ return __builtin_ctz((unsigned)x); }
inline U edge(int a, int b){
    if(a<b) swap(a,b);
    assert(a!=b);
    return U(1) << (a*(a-1)/2+b);
}
struct Graph {
    int n;
    int N[M]{};
    int vertices() const {return (1<<n)-1;}
    Graph(int m, U id): n(m) {
        for(int a=0;a<n;++a) for(int b=0;b<a;++b) if(id&edge(a,b)){
            N[a]|=1<<b;
            N[b]|=1<<a;
        }
    }
    int maxdeg() const {
        int d=0;
        for(int a=0;a<n;++a) d=max(d,count(N[a]));
        return d;
    }
    Graph add(int s) const {
        Graph g=*this;
        g.N[n]=s;
        for(int t=s;t;t&=t-1) g.N[bit(t)]|=1<<n;
        ++g.n;
        return g;
    }
    // The cells are ordered. Refine by counts into every cell, then
    // individualize a vertex of a smallest nonsingleton cell.
    using Cells=array<int,M>;
    U label(Cells c,int m) const {
        for(int i=0;i<m;++i) {
            bool changed=false;
            for(int j=0;j<m;++j) if(count(c[j])>=2) {
                int t[M+1]{}, kinds=0;
                for(int s=c[j];s;s&=s-1) {
                    int x=bit(s);
                    int &z=t[count(N[x]&c[i])];
                    if(!z) ++kinds;
                    z|=1<<x;
                }
                if(kinds==1) continue;
                for(int a=m-1;a>j;--a) c[a+kinds-1]=c[a];
                for(int z:t) if(z) c[j++]=z;
                m+=kinds-1;changed=true;
                break;
            }
            if(changed)i=-1;
        }
        if(m==n) {
            U id=0;
            for(int i=1;i<m;++i) for(int j=0;j<i;++j)
                if(N[bit(c[i])]&c[j]) id|=edge(i,j);
            return id;
        }
        int j=-1;
        for(int i=0;i<m;++i)
            if(count(c[i])>1 && (j<0 || count(c[i])<count(c[j]))) j=i;
        for(int i=m;i>j;--i)c[i]=c[i-1];
        U best=~U(0);
        int chosen=0, original=c[j];
        for(int s=original;s;s&=s-1) {
            int x=bit(s);
            bool same=false;
            for(int a=chosen;a;a&=a-1) {
                int y=bit(a);
                if(((N[x]^N[y])&~((1<<x)|(1<<y)))==0){same=true;break;}
            }
            if(same)continue; // their transposition preserves all current cells
            chosen|=1<<x;
            c[j]=1<<x; c[j+1]=original^c[j];
            best=min(best,label(c,m+1));
        }
        return best;
    }
    U canonical() const {return label({vertices()},1);}
};
