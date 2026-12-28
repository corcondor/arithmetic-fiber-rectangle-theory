#pragma once
#include "join13.hpp"
namespace Tree {
// A subset of the parent's switching automorphisms is enough for pruning.
// Keep a row whenever no stored automorphism sends it to a smaller row.
// Even if the list is truncated, a minimum always survives.
struct Automorphisms {
    struct Map {
        uint16_t p[64],q[64];
        void init(const Graph<12>& g,const int *perm){
            p[0]=g.a[perm[0]];q[0]=0;
            for(int i=1;i<64;i++){
                int r=low(i);
                p[i]=p[i&(i-1)]^(1<<perm[r]);
                q[i]=q[i&(i-1)]^(1<<perm[r+6]);
            }
        }
        bool smaller(int r)const{
            int y=p[r&63]^q[r>>6];
            if(y&1)y^=4095;
            return y<r;
        }
    };
    static constexpr int limit=48;
    Map maps[limit];
    int n=0;
    void compute(const Graph<12>& g){
        int cand[12],order[12],p[12];
        n=0;
        for(int i=0;i<12;i++){
            int z=0;
            for(int j=0;j<12;j++)z|=(g.d[j]==g.d[i])<<j;
            cand[i]=z;order[i]=i;
        }
        sort(order,order+12,[&](int i,int j){return pc(cand[i])<pc(cand[j]);});
        auto search=[&](auto&& rec,int l,int rem)->void{
            if(l==12){
                bool id=true;
                for(int i=0;i<12;i++)id&=(i==p[i]);
                if(!id)maps[n++].init(g,p);
                return;
            }
            int i=order[l];
            for(int b=cand[i]&rem;b;b&=b-1){
                int j=low(b),r=1;
                for(;r<l;r++)if(g.tri(order[0],order[r],i)!=g.tri(p[order[0]],p[order[r]],j))break;
                if(r<l)continue;
                p[i]=j;rec(rec,l+1,rem^(1<<j));if(n==limit)return;
            }
        };
        search(search,0,4095);
    }
    bool keep(int r)const{
        for(int i=0;i<n;i++)if(maps[i].smaller(r))return false;
        return true;
    }
};
struct Candidate13{
    U hash,id;
    bool operator<(const Candidate13& c)const{return hash<c.hash;}
};
inline U graph12(U id,const vector<U>& par){
    return par[id>>21]|(((id>>11)&1023)<<45);
}
inline int r13(U id){return int((id&2047)<<1);}
inline Graph<13> graph13(U id,const vector<U>& par){
    Graph<13> d(0);Graph<12> g(graph12(id,par));int r=r13(id),t=0;
    d.a[12]=r;
    for(int i=0;i<12;i++){
        d.a[i]=g.a[i]|((r>>i&1)<<12);
        int x=pc(g.a[i]^r);
        if(r>>i&1)x=12-x;
        d.d[i]=g.d[i]+x;t+=x;
    }
    d.d[12]=t/2;return d;
}
// A base-2^bits array of saturating counters, 10 per 32-bit word.
// The exact occupancy below the threshold is protected by compare/exchange.
struct Bins{
    static const int limit=5;
    int bits;
    U len;
    unique_ptr<atomic<uint32_t>[]> a;
    explicit Bins(int b):bits(b),len(((U(1)<<bits)+9)/10),a(new atomic<uint32_t>[len]){
        for(U i=0;i<len;i++)a[i].store(0,memory_order_relaxed);
    }
    void insert(uint32_t t){
        uint32_t h=t/10,d=3*(t%10);
        uint32_t v=a[h].load(memory_order_relaxed);
        while(((v>>d)&7)<limit)
            if(a[h].compare_exchange_weak(v,v+(1u<<d),memory_order_relaxed))break;
    }
};
inline uint32_t index13(U hash,int pass,int bits){
    if(pass==0)return uint32_t(hash>>(64-bits));
    if(pass==1)return uint32_t(hash&((U(1)<<bits)-1));
    return uint32_t(mix(hash+U(pass)*0x607db29d76b49495ULL)>>(64-bits));
}
struct Filter{
    int pass,bits;
    vector<U> flags;
    U marked=0;
    Filter(const Bins& bins,int p):pass(p),bits(bins.bits),flags(U(1)<<(bits-6),0){
        U cap=U(1)<<bits;
        U i=0;U freq[6]={};
        for(U j=0;j<bins.len;j++){
            uint32_t t=bins.a[j].load(memory_order_relaxed);
            for(int k=0;k<10&&i<cap;k++,i++,t>>=3){
                unsigned z=t&7;assert(z<=5);freq[z]++;
                if(z==5)flags[i>>6]|=U(1)<<(i&63);
            }
        }
        marked=freq[5];
        cout<<"pass "<<pass+1<<" bits "<<bits<<" bins(0,1,2,3,4,5+)";print_vec(freq);cout<<endl;
    }
    bool hit(U hash)const{
        U i=index13(hash,pass,bits);
        return (flags[i>>6]>>(i&63))&1;
    }
};
}
