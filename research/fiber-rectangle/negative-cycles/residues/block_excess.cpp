// Compute the dyadic increments for the joint congruences of negative cycle counts.
// Every row entry is in Z/(2^K). Unsigned overflow preserves the K low bits.
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Row = std::vector<Word>;
using Rows = std::vector<Row>;

static int val(Word x) {
    assert(x);
    return __builtin_ctzll(x);
}

struct Transfer {
    int K, d;
    Word mask;

    explicit Transfer(int k) : K(k), d(0), mask((Word(1) << k) - 1) {
        while (d-__builtin_popcount(unsigned(d))<K) ++d;
    }

    // Return log2 of the first 'cut' columns' image size. The last columns
    // of the submodule with zero first columns are returned as generators.
    std::pair<int,Rows> reduce(Rows rows, int width, int cut) const {
        Rows kernel;
        int bits=0;
        for (int c=0; c<width && !rows.empty(); ++c) {
            int best=K, which=-1;
            for (int i=0;i<int(rows.size());++i) {
                Word x=rows[i][c];
                if (x && val(x)<best) {
                    best=val(x);
                    which=i;
                    if (!best) break;
                }
            }
            if (which==-1) continue;
            Row pivot=std::move(rows[which]);
            if (which!=int(rows.size())-1) rows[which]=std::move(rows.back());
            rows.pop_back();
            Word odd=pivot[c]>>best, inv=1;
            for (int i=1;i<K;i*=2) inv*=2-odd*inv;
            for (int j=c;j<width;++j) pivot[j]=(pivot[j]*inv)&mask;
            assert(pivot[c]==(Word(1)<<best));
            if (c<cut) bits+=K-best;
            else kernel.emplace_back(pivot.begin()+cut,pivot.end());
            for (Row &r:rows) if (r[c]) {
                Word z=r[c]>>best;
                for (int j=c;j<width;++j) r[j]=(r[j]-z*pivot[j])&mask;
                assert(r[c]==0);
            }
            // Keeping this row is necessary over a non-field.
            if (best) {
                bool nz=false;
                for (int j=c;j<width;++j) {
                    pivot[j]=(pivot[j]<<(K-best))&mask;
                    nz|=pivot[j]!=0;
                }
                if (nz) rows.push_back(std::move(pivot));
            }
        }
        for (const Row &r:rows) for (Word x:r) assert(x==0);
        return {bits,std::move(kernel)};
    }

    // P is the incoming polynomial. Q is the outgoing polynomial. At a
    // singleton of weight q, a zero observation means Q(0)=0 and Q-P in 2^(K-q).
    Rows leaf(int q) const {
        Rows H;
        for (int i=0;i<d;++i) {
            if (i) {
                Row r(2*d);
                r[i]=r[i+d]=1;
                H.push_back(std::move(r));
            }
            if (q) {
                Row r(2*d);
                r[i]=Word(1)<<(K-q);
                H.push_back(std::move(r));
            }
        }
        return H;
    }

    // Translation of the high half by L, replacing each P(T) by P(T-L).
    Rows shift(const Rows &source, Word L) const {
        Rows powers(d,Row(d));
        powers[0][0]=1;
        for (int i=1;i<d;++i) for (int j=0;j<=i;++j)
            powers[i][j]=((j?powers[i-1][j-1]:0)-L*powers[i-1][j])&mask;
        Rows out;
        for (const Row &r:source) {
            Row a(2*d);
            for (int o:{0,d}) for (int i=0;i<d;++i) if (r[o+i])
                for (int j=0;j<=i;++j) a[o+j]+=r[o+i]*powers[i][j];
            for (Word &x:a) x&=mask;
            out.push_back(std::move(a));
        }
        return out;
    }

    std::pair<int,Rows> join(const Rows &top, const Rows &bottom, Word L) const {
        Rows A=shift(top,L), V, joint;
        for (const Row &r:A) {
            Row j(3*d);
            for (int i=0;i<d;++i) {
                j[i]=r[d+i];
                j[d+i]=r[i];
            }
            joint.push_back(std::move(j));
        }
        for (const Row &r:bottom) {
            Row j(3*d);
            for (int i=0;i<d;++i) {
                j[i]=(-r[i])&mask;
                j[2*d+i]=r[d+i];
            }
            joint.push_back(std::move(j));
            V.emplace_back(r.begin(),r.begin()+d);
        }
        Rows U=reduce(std::move(A),2*d,d).second;
        int base=reduce(V,d,d).first;
        V.insert(V.end(),U.begin(),U.end());
        int gain=reduce(std::move(V),d,d).first-base;
        assert(gain>=0);
        return {gain,reduce(std::move(joint),3*d,d).second};
    }

    void run() const {
        std::vector<Rows> R;
        for (int q=0;q<=K;++q) R.push_back(leaf(q));
        Word total=0;
        std::cout << "K " << K << " D " << d << "\n";
        std::cout << "height increment excess\n";
        for (int b=1;b<=K;++b) {
            int check=-1;
            for (int q=0;q<=K-b;++q) {
                auto pair=join(R[q+1],R[q],Word(1)<<(b-1));
                if (q==0) check=pair.first;
                assert(check==pair.first);
                R[q]=std::move(pair.second);
            }
            total=2*total+Word(check);
            std::cout << b << ' ' << check << ' ' << total << std::endl;
        }
    }
};
int main(int argc,char**argv) {
    int k=argc==1?56:std::atoi(argv[1]);
    if (k<1 || k>61) return 2;
    Transfer t(k);
    t.run();
}
