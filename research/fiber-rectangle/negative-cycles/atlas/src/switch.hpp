// Negative-edge bit (i,j), 1<=i<j<n, in (j-1)(j-2)/2+i-1, vertex 0 all +.
// Exact switching isomorphism by matching triangle signs.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <numeric>
#include <utility>
#include <chrono>
#include <map>
#include <unordered_map>
using namespace std;
using U=uint64_t;using I=int64_t;
inline int ix(int j){return (j-1)*(j-2)/2;}
inline int pc(int x){return __builtin_popcount(unsigned(x));}
inline int low(int x){return __builtin_ctz(unsigned(x));}
inline double sec(){static auto t0=chrono::steady_clock::now();return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}
template<int N>
struct Graph{
    int a[N]={},d[N]={};
    Graph(U g){
        for(int j=2;j<N;j++){
            a[j]|=((g>>ix(j))&((1u<<(j-1))-1))<<1;
            for(int b=a[j];b;b&=b-1) a[low(b)]|=1<<j;
        }
        for(int i=0;i<N;i++)
            for(int j=i+1;j<N;j++){
                int t=pc(a[i]^a[j]);
                if((a[i]>>j)&1)t=N-t;
                d[i]+=t;d[j]+=t;
            }
        for(int i=0;i<N;i++)d[i]>>=1;
    }
    int s(int i,int j)const{return 1-2*((a[i]>>j)&1);}
    int tri(int i,int j,int k)const{return ((a[i]>>j)^(a[i]>>k)^(a[j]>>k))&1;}
    int b3()const{return accumulate(d,d+N,0)/3;}
    bool iso(const Graph<N>& h)const{
        int c[N],ord[N],v[N];
        for(int i=0;i<N;i++){
            c[i]=0;ord[i]=i;
            for(int j=0;j<N;j++)if(d[i]==h.d[j])c[i]|=1<<j;
            if(c[i]==0)return false;
        }
        sort(ord,ord+N,[&](int i,int j){return pc(c[i])<pc(c[j]);});
        auto back=[&](auto &&rec,int k,int unused)->bool{
            if(k==N)return true;
            for(int b=c[ord[k]]&unused;b;b&=b-1){
                int i=low(b),l=1;
                for(;l<k;l++)if(tri(ord[0],ord[l],ord[k])!=h.tri(v[0],v[l],i))break;
                if(l<k)continue;
                v[k]=i;
                if(rec(rec,k+1,unused^(1<<i)))return true;
            }
            return false;
        };
        return back(back,0,(1<<N)-1);
    }
    U key()const{
        int col[N]={};
        for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
            int t=pc(a[i]^a[j]);if((a[i]>>j)&1)t=N-t;
            col[i]+=t*t;col[j]+=t*t;
        }
        U code=0;
        for(int i=0;i<N;i++){
            U v=col[i]+U(d[i])*8191+47;
            v*=0x9e3779b97f4a7c15ULL;v^=v>>21;v*=0xc4ceb9fe1a85ec53ULL;code+=v^(v>>30);
        }
        return code;
    }
    // Extend by one vertex, retaining only cases in which it has minimum triangle degree.
    template<class Fun>
    void extend(U g,Fun fun)const{
        for(int y=0;y<(1<<(N-1));y++){
            int r=y<<1;
            int t[N],sum=0;
            for(int i=0;i<N;i++){
                int val=pc(a[i]^r);
                if(r>>i&1)val=N-val;
                sum+=val;t[i]=d[i]+val;
            }
            if((sum>>1)>*min_element(t,t+N))continue;
            fun(g|(U(y)<<ix(N)));
        }
    }
};
template<int N>
vector<U> grow(const vector<U>& pars,size_t expect){
    unordered_multimap<U,U> seen;seen.reserve(expect);
    vector<U> output;output.reserve(expect);
    for(U p:pars){
        Graph<N-1> h(p);
        h.extend(p,[&](U v){
            Graph<N> g(v);
            U key=g.key();
            auto range=seen.equal_range(key);
            for(auto it=range.first;it!=range.second;it++)if(g.iso(Graph<N>(it->second)))return;
            seen.emplace(key,v);output.push_back(v);
        });
    }
    cerr<<"generated n="<<N<<": "<<output.size()<<" classes in cumulative "<<sec()<<"s\n";
    assert(output.size()==expect);
    return output;
}
inline vector<U> parents(int n){
    sec();vector<U> v={0};
    if(n>=3)v=grow<3>(v,2);
    if(n>=4)v=grow<4>(v,3);
    if(n>=5)v=grow<5>(v,7);
    if(n>=6)v=grow<6>(v,16);
    if(n>=7)v=grow<7>(v,54);
    if(n>=8)v=grow<8>(v,243);
    if(n>=9)v=grow<9>(v,2038);
    if(n>=10)v=grow<10>(v,33120);
    if(n>=11)v=grow<11>(v,1182004);
    return v;
}
