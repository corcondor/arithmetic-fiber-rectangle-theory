// Positive fundamental discriminants which split every tested prime.
// Original questions by Yuta Shibahara (corcondor).
// Joint research by Yuta Shibahara and AI. C++17 with assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions are part of the verification
#endif

using Word = std::uint64_t;
using std::vector;
constexpr std::size_t batch=512;
constexpr int wheel=8, stages=12;
struct Row {
    int p;
    int step;
    std::array<unsigned char,256> ok{};
    std::array<Word,batch+256> masks{};
    explicit Row(int q):p(q),step(0){
        assert(4<p && p<256);
        for(int j=1;j<p;j++)ok[j*j%p]=1;
    }
    void prepare(Word M){
        for(int s=1;s<p;s++)if((M*64*s)%p==1)step=s;
        assert(step>0);
        for(std::size_t k=0;k<masks.size();k++){
            Word w=0;
            for(unsigned i=0;i<64;i++)
                if(ok[((64*k+i)*M)%p])w |= Word(1)<<i;
            masks[k]=w;
        }
    }
    const Word * start(Word a) const {
        return masks.data()+((a%p)*step)%p;
    }
};
static bool prime(int n){
    for(int i=2;i*i<=n;i++)if(n%i==0)return false;
    return n>=2;
}
static bool fund(Word x){
    if(x<=1)return false;
    if(x%4!=1){
        if(x%4)return false;
        x/=4;
        if(x%4!=2 && x%4!=3)return false;
    }
    for(Word i=2;i*i<=x;i++)if(x%(i*i)==0)return false;
    return true;
}
static int bit(Word z){
    assert(z);
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(z);
#else
    int i=0;
    while((z&1)==0){i++; z>>=1;}
    return i;
#endif
}
struct Sieve{
    Word M=1, seen=0,passed=0,squares=0;
    vector<Row> rows;
    vector<Word> hits;
    void setup(int top){
        for(int p=5;p<=top;p++)if(p!=11 && prime(p))rows.emplace_back(p);
        assert(rows.size()>=wheel+stages);
        for(int i=0;i<wheel;i++)M*=rows[i].p;
        for(int i=wheel;i<wheel+stages;i++)rows[i].prepare(M);
        assert(M==3038795305ULL);
        std::cout<<"Primes "<<rows.size()<<", wheel "<<M<<" through "<<rows[wheel-1].p<<", last "<<rows.back().p<<"\n";
    }
    void test(Word x){
        for(std::size_t i=wheel+stages;i<rows.size();i++)
            if(!rows[i].ok[x%rows[i].p])return;
        passed++;
        // Integer square test. Search upper endpoint is below 2^28.
        Word l=0,r=Word(1)<<28;
        while(l+1<r){
            Word h=(l+r)/2;
            if(h*h<=x)l=h;else r=h;
        }
        if(l*l==x){squares++;return;}
        if(!fund(x))return;
        for(auto &r0:rows)assert(r0.ok[x%r0.p]);
        hits.push_back(x);
    }
    template<int i> void merge(Word *out, Word a, int n){
        auto t=rows[wheel+i].start(a);
        if constexpr(i==0){
            std::copy_n(t,n,out);
        }else{
            for(int j=0;j<n;j++)out[j]&=t[j];
        }
        if constexpr(i+1<stages)merge<i+1>(out,a,n);
    }
    void take(Word a,Word s, int length){
        ++seen;
        a+=M*64*s;
        alignas(64) Word bits[batch];
        merge<0>(bits,a,length);
        for(int i=0;i<length;i++){
            Word w=bits[i];
            while(w){
                test(a+M*(64*i+bit(w)));
                w &= w-1;
            }
        }
    }
    void rec(int k, Word a, Word u, Word s, int length){
        if(k==wheel){take(a,s,length);return;}
        const auto &t=rows[k];
        for(int h=0;h<t.p;h++,a+=u)if(t.ok[a%t.p])rec(k+1,a,u*t.p,s,length);
    }
    void scan(Word start,int length){
        assert(length>0 && length<=int(batch) && start+length<300000);
        passed=squares=seen=0;
        hits.clear();
        rec(0,0,1,start,length);
        assert(seen==5987520);
        Word lo=M*64*start,hi=M*64*(start+length);
        std::sort(hits.begin(),hits.end());
        std::cout<<"["<<lo<<", "<<hi<<")"<<", passed "<<passed<<", squares "<<squares<<", fundamental "<<hits.size()<<"\n";
        for(Word x:hits)std::cout<<"D "<<x<<"\n";
        std::cout.flush();
    }
};
int main(int argc,char **argv){
    Sieve v;
    int p=argc>1?std::atoi(argv[1]):223;
    int n=argc>2?std::atoi(argv[2]):512;
    int j=argc>3?std::atoi(argv[3]):0;
    assert(p>=103 && p<=251 && n>0 && n<=200000 && j>=0 && j<=90000);
    v.setup(p);
    while(n>0){
        int m=std::min(n,int(batch));
        v.scan(j,m);
        n-=m;
        j+=m;
    }
}
