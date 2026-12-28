#pragma once
#include "stream13.hpp"
#include <cstdio>
#include <cmath>
namespace Tree { namespace Full {
// A candidate's short key is the first 38 bits of its signature. Equal NCVs
// have equal short keys AND equal b3, regardless of any numerical collisions.
// Store each key as a bucket number and a 16-bit remainder, with lossless spill.
constexpr int BHEAD=22,BTAIL=16,B=BHEAD+BTAIL;
constexpr unsigned NB=1u<<BHEAD;
inline U shortkey(U value){return value>>(64-B);}
struct ItemCount{
    U keys=0,hits=0,sum=0;
};
inline string partname(int L,int H,int step){
    return string("part13_")+to_string(L)+"_"+to_string(H)+(step==1?"":"_d"+to_string(step))+".dat";
}
inline void delta_write(ostream& o,U n){
    while(n>=128){o.put(char((n&127)|128));n>>=7;}
    o.put(char(n));
}
inline U delta_read(istream& in){
    U k=0;
    for(int i=0;i<56;i+=7){
        int c=in.get();assert(c>=0);
        k|=U(c&127)<<i;
        if(c<128)return k;
    }
    abort();
}
constexpr U magic=0x4E43563133414203ULL;
struct Manifest{
    U version=magic;
    int L,H,step,bits=B;
    Sweep counts;
    ItemCount item;
    Manifest(int l=0,int h=0,int div=1):L(l),H(h),step(div){}
    void report()const{
        counts.report(L,H);
        cout<<"divisor "<<step<<" bits "<<bits<<" repeated keys "<<item.keys<<" hits "<<item.hits
            <<" key checksum "<<item.sum<<endl;
    }
    void put(ostream& o)const{
        o.write(reinterpret_cast<const char*>(this),sizeof *this);
        if(!o)throw runtime_error("manifest write error");
    }
    void get(istream& in){
        in.read(reinterpret_cast<char*>(this),sizeof *this);
        if(!in||version!=magic||bits!=B)throw runtime_error("incompatible part file");
    }
};
// Binary parts are temporary, machine-local checkpoints. Recreate them with
// record when changing compiler, ABI, or the order of the 11-vertex roots.
struct Buckets{
    using Atomic=atomic<uint32_t>;
    unique_ptr<Atomic[]> used;
    unique_ptr<uint16_t[]> slot;
    vector<vector<U>> overflow;
    unsigned cap;
    Buckets(int threads,U count):used(new Atomic[NB]),overflow(threads){
        cap=(unsigned)((count+NB-1)/NB);
        // Extra capacity only affects speed / memory, never correctness.
        cap+=2*int(sqrt(double(cap))+1)+2;
        cerr<<"bucket capacity "<<cap<<" base MiB "<<(U(NB)*(sizeof(Atomic)+cap*2)>>20)<<endl;
        slot.reset(new uint16_t[U(NB)*cap]);
        for(unsigned i=0;i<NB;i++)used[i].store(0,memory_order_relaxed);
    }
    inline void operator()(int tid,U val,U,int){
        U k=shortkey(val);
        unsigned b=k>>BTAIL;
        unsigned n=used[b].fetch_add(1,memory_order_relaxed);if(n==UINT32_MAX)abort();
        if(n<cap)slot[U(b)*cap+n]=uint16_t(k);
        else overflow[tid].push_back(k);
    }
    void save(Manifest& a) {
        vector<U> spill;
        size_t size=0;
        for(auto &v:overflow)size+=v.size();
        spill.reserve(size);
        for(auto &v:overflow){spill.insert(spill.end(),v.begin(),v.end());vector<U>().swap(v);}
        sort(spill.begin(),spill.end());
        string name=partname(a.L,a.H,a.step);
        ofstream out(name,ios::binary);
        a.put(out);
        U last=0,n=0,s=0;
        vector<uint16_t> temp;
        for(unsigned b=0;b<NB;b++){
            unsigned k=used[b].load(memory_order_relaxed);n+=k;
            if(k<2)continue;
            auto p=slot.get()+U(b)*cap;
            if(k>cap){
                temp.assign(p,p+cap);
                for(unsigned j=cap;j<k;j++){
                    assert(s<spill.size()&&(spill[s]>>BTAIL)==b);
                    temp.push_back(uint16_t(spill[s++]));
                }
                p=temp.data();
            }
            sort(p,p+k);
            for(unsigned i=1;i<k;){
                if(p[i]!=p[i-1]){i++;continue;}
                unsigned j=i+1;while(j<k&&p[j]==p[i])j++;
                U key=(U(b)<<BTAIL)|p[i];
                a.item.hits+=j-i+1;a.item.keys++;a.item.sum+=mix(key);
                delta_write(out,key-last);last=key;
                i=j+1;
            }
        }
        assert(n==a.counts.reps&&s==size);
        auto bytes=out.tellp();out.seekp(0);a.put(out);
        out.close();if(!out)throw runtime_error("part write failed");
        cout<<"overflow "<<s<<" saved "<<name<<" bytes "<<bytes<<endl;
    }
};
inline void record(const vector<U>& roots,int threads,int step,int L,int H,U rows){
    Manifest m(L,H,step);
    Buckets data(threads,rows);
    m.counts=scan<true>(roots,L,H,threads,step,data);
    assert(m.counts.reps==rows);
    data.save(m);m.report();
    cerr<<"record time "<<sec()<<endl;
}
struct KeySelection{
    static constexpr int indexbits=21,bitmapbits=26;
    vector<uint32_t> index,packed;
    vector<U> bitmap;
    int shard[144]={};
    U hits=0;
    Sweep expected;
    vector<Manifest> parts;
    KeySelection(int L,int H,int step,const vector<int>& ends){
        vector<U> keys;
        int l=L,p=0;
        assert(!ends.empty()&&ends.back()==H&&ends.size()<=144);
        for(int h:ends){
            assert(l<=h&&h<=H);
            ifstream in(partname(l,h,step),ios::binary);
            Manifest m;m.get(in);
            assert(m.L==l&&m.H==h&&m.step==step);
            expected.add(m.counts);hits+=m.item.hits;
            for(int t=l;t<=h;t++)shard[t]=p;
            U k=0,sum=0;
            for(U j=0;j<m.item.keys;j++){
                U d=delta_read(in);assert(d||!j);k+=d;assert(k<(U(1)<<B));
                sum+=mix(k);keys.push_back((k<<8)|p);
            }
            assert(sum==m.item.sum&&in.peek()==EOF);
            parts.push_back(m);l=h+1;p++;
        }
        assert(keys.size()<UINT32_MAX);
        cerr<<"combined parts "<<p<<" keys "<<keys.size()<<" hits "<<hits<<endl;
        sort(keys.begin(),keys.end());
        index.resize((1<<indexbits)+1);
        packed.resize(keys.size());
        bitmap.resize(1<<(bitmapbits-6));
        unsigned s=0;
        for(unsigned j=0;j<unsigned(keys.size());j++){
            auto k=keys[j]>>8;
            while(s<=(k>>(B-indexbits)))index[s++]=j;
            // Full low 30 bits are retained (17 key bits and 8 shard bits suffice).
            packed[j]=uint32_t(keys[j]&((1U<<30)-1));
            auto t=k>>(B-bitmapbits);
            bitmap[t>>6]|=U(1)<<(t&63);
        }
        while(s<index.size())index[s++]=unsigned(keys.size());
    }
    bool keep(U val,int b)const{
        auto k=shortkey(val);
        auto u=k>>(B-bitmapbits);
        if(!(bitmap[u>>6]>>(u&63)&1))return false;
        auto pos=k>>(B-indexbits);
        uint32_t r=uint32_t(((k<<8)|shard[b])&((1U<<30)-1));
        for(auto j=index[pos];j<index[pos+1];j++)if(packed[j]==r)return true;
        return false;
    }
    void check(const Sweep& x)const{
        assert(x.classes==expected.classes&&x.reps==expected.reps
            &&x.value_sum==expected.value_sum&&x.id_sum==expected.id_sum);
        for(int t=0;t<=143;t++)assert(x.cnt[t]==expected.cnt[t]);
    }
};
}}
