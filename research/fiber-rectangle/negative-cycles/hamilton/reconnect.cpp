// Perfect matchings on the endpoints of k cuts. C++17. No input files.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <tuple>
using namespace std;

constexpr int K = 9;  // all unlabelled loop subsets fit into 2^(K/2) masks
using u64 = uint64_t;
using Key = tuple<int,int,int>;  // number of loops, number of tours, rank
int k, blue[2*K], pathmate[2*K], component[2*K];
map<Key,u64> hist;

bool one_cycle(int subset) {
    // Travel alternately on a new pairing and on the fixed path pairing.
    int v = 0, length = 0;
    do {
        int w = (subset & component[v]) ? blue[v] : (v^1);
        v = pathmate[w];
        ++length;
    } while(v);
    return length == k;
}

void observe() {
    int loops = 0;
    for (int i=0; i<2*k; ++i) component[i]=0;
    for (int i=0; i<2*k; ++i) if (!component[i]) {
        int v=i;
        do {
            component[v] = component[v^1] = 1<<loops;
            v=blue[v^1];
        } while (v!=i);
        ++loops;
    }
    assert(loops<=k/2);
    int pivot[K/2]={}, rank=0, tours=1;
    for (int mask=1; mask<(1<<loops); ++mask) if (one_cycle(mask)) {
        ++tours;
        int w=mask;
        for(int j=0; j<loops && w; ++j) if (w & (1<<j)) {
            if (pivot[j]) w^=pivot[j];
            else { pivot[j]=w; ++rank; break; }
        }
    }
    assert(tours<=(1<<rank) && rank<tours);
    ++hist[Key{loops,tours,rank}];
}

void rec(unsigned unused) {
    if (!unused) { observe(); return; }
    const int i=__builtin_ctz(unused);
    unsigned rest=unused ^ (1u<<i);
    for(unsigned candidates=rest & ~(1u<<(i^1)); candidates; candidates &= candidates-1) {
        const int j=__builtin_ctz(candidates);
        blue[i]=j; blue[j]=i;
        rec(rest^(1u<<j));
    }
}

int main() {
    cout<<"# cuts loops tours rank matchings\n";
    for (k=0; k<=K; ++k) {
        for(int i=0;i<2*k;i+=2) {
            int v=(i+2)%(2*k);
            pathmate[i+1]=v; pathmate[v]=i+1;
        }
        hist.clear();
        rec((1u<<(2*k))-1);
        u64 total=0;
        for(auto const& [key,count] : hist) {
            auto [loops,tours,rank]=key;
            cout<<k<<' '<<loops<<' '<<tours<<' '<<rank<<' '<<count<<'\n';
            total+=count;
        }
        // Inclusion-exclusion on forbidden red pairs.
        int64_t target=0, choose=1;
        for(int i=0;i<=k;++i) {
            int64_t v=choose;
            for(int j=1;j<2*(k-i);j+=2) v*=j;
            target+=(i%2 ? -v:v);
            choose=choose*(k-i)/(i+1);
        }
        assert(target>=0 && total==static_cast<u64>(target));
    }
}
