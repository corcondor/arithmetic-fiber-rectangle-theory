// Labelled counts for Hamiltonian signed simple graphs through eight vertices.
// Enumerate hosts through one fixed tour, normalize its spanning path by switching,
// weight each host by the inverse number of tours, then remove the distinguished tour.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using U = uint32_t;
using Big = uint64_t;
constexpr int maxn=8;
enum Columns {HOST, SIGNED, MONO, NONTRIV, TEMPLATE, OUTSIDE, OUT_TEMPLATE,
              POS_NONTRIV, POS_OUT, DEGTWO, NONTRIV_MIN3, NCOL};
using Row = array<Big,NCOL>;
int n;
U e[maxn][maxn], vertex[maxn], anti, closing, splitAt[maxn];

void solve() {
    int m=0;
    U path=0, fixed=0;
    anti=0;
    for(int i=0;i<n;++i) vertex[i]=splitAt[i]=0;
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) {
        U a=1u<<m++;
        e[i][j]=e[j][i]=a;
        vertex[i]|=a; vertex[j]|=a;
        if (j==i+1) path|=a;
        if ((j-i)%2==0) anti|=a;  // switch all-negative along 0,...,n-1
        for(int v=i+1;v<j;++v) splitAt[v]|=a;
    }
    closing=e[0][n-1];
    splitAt[0]=splitAt[n-1]=closing;
    fixed=path|closing;
    const U full=(1u<<m)-1, optional=full^fixed;
    vector<U> tours;
    vector<int> seq(n);
    iota(seq.begin(),seq.end(),0);
    do {
        if(seq[1]>seq.back()) continue;
        U h=0;
        for(int j=0;j<n;++j)h|=e[seq[j]][seq[(j+1)%n]];
        tours.push_back(h);
    } while(next_permutation(seq.begin()+1,seq.end()));
    int T=int(tours.size());
    vector<Row> byH(T+1);
    for (U sub=optional;;sub=(sub-1)&optional) {
        U g=fixed|sub;
        U basis[32]={};
        int rank=0, h=0;
        for(U d:tours) if((d&g)==d) {
            ++h;
            U x=(fixed^d)&~path;
            while(x) {
                int i=31-__builtin_clz(x);
                if(basis[i]) x^=basis[i];
                else {basis[i]=x; ++rank; break;}
            }
        }
        // Solve the homogeneous equations in order of increasing pivot.
        vector<U> kernel(1,0);
        for(int i=0;i<m;++i) if((g&~path)&(1u<<i)) {
            if(basis[i]) {
                for(U& v:kernel) if(__builtin_parity(v&basis[i])) v|=1u<<i;
            } else {
                size_t size=kernel.size();
                for(size_t j=0;j<size;++j) kernel.push_back(kernel[j]|(1u<<i));
            }
        }
        int dim=__builtin_popcount(g)-n+1;
        assert(kernel.size()==(1u<<(dim-rank)));
        const U opposite=anti&g;
        vector<U> templ;
        bool has2=false;
        for(int v=0;v<n;++v) if(__builtin_popcount(g&vertex[v])==2) {
            has2=true;
            if(n==3) continue;
            U ab=g&e[(v+n-1)%n][(v+1)%n];
            // All canonical core signs. Either parity on the two spokes,
            // either sign on the optional base edge ab, then tree normalization.
            for(U w:{0u,opposite}) for(U y:{0u,splitAt[v]&g}) for(U z:{0u,ab})
                templ.push_back(w^y^z);
        }
        sort(templ.begin(),templ.end());
        templ.erase(unique(templ.begin(),templ.end()),templ.end());
        Row& row=byH[h];
        ++row[HOST];
        row[SIGNED]+=1ull<<dim;
        row[MONO]+=kernel.size();
        size_t got=0;
        for(U x:kernel) {
            bool sit=binary_search(templ.begin(),templ.end(),x);
            got+=sit;
            if(x==0 || x==opposite) continue;
            ++row[NONTRIV];
            row[TEMPLATE]+=sit;
            row[DEGTWO]+=has2;
            row[NONTRIV_MIN3]+=!has2;
            bool positive=!(x&closing);
            row[POS_NONTRIV]+=positive;
            // The fixed tour minus v is a spanning path of G-v.
            // The sign on every surviving edge must agree with its path product.
            int balancing=0;
            for(int v=0;v<n;++v) {
                U required=positive?0u:splitAt[v];
                if(!((x^required)&(g&~vertex[v]))) ++balancing;
            }
            if(balancing<2) {
                ++row[OUTSIDE];
                row[OUT_TEMPLATE]+=sit;
                row[POS_OUT]+=positive;
            }
        }
        assert(got==templ.size());
        if(!sub) break;
    }
    Row ans{};
    for(int h=1;h<=T;++h) for(int col=0;col<NCOL;++col) {
        Big weight=Big(T)*(col==HOST?1ull:1ull<<(n-1));
        Big q=weight*byH[h][col];
        assert(q%h==0);
        ans[col]+=q/h;
    }
    assert(ans[DEGTWO]+ans[NONTRIV_MIN3]==ans[NONTRIV]);
    cout<<n;
    for(Big v:ans) cout<<' '<<v;
    cout<<'\n'<<flush;
}

int main() {
    cout<<"# n hosts signed mono other template unlisted unlisted_template"
          " other_positive unlisted_positive other_deg2 other_min3\n";
    for(n=3;n<=maxn;++n) solve();
}
