// Exhaust the same-parent case for vertex-deleted negative cycle vectors.
// g++ -O3 -march=native -std=c++17 -fopenmp same_card.cpp -o same_card
// Inputs for n>=12: s11.bin from the census. A divisor above 1 samples
// indices of initial parents and is for timing only.
// ./same_card n threads [divisor [residue]]
#include "stream13.hpp"
#define NCV_CARDS_LIBRARY
#include "check_cards.cpp"
#include <iomanip>
#include <limits>
struct Counts{
    U parents=0,used=0,tried=0,raw=0,kept=0,tied=0,check=0,noniso=0,slow=0;
    array<U,16> cut{};
    void add(const Counts& c){
        parents+=c.parents;used+=c.used;tried+=c.tried;raw+=c.raw;kept+=c.kept;
        tied+=c.tied;check+=c.check;noniso+=c.noniso;slow+=c.slow;
        for(int i=0;i<16;i++)cut[i]+=c.cut[i];
    }
    void report()const{
        cout<<"parents "<<parents<<" active "<<used<<" tried "<<tried<<" max "<<raw<<" kept "<<kept
            <<" tied "<<tied<<" checked "<<check<<" noniso "<<noniso<<" dp "<<slow<<endl;
        for(int i=0;i<16;i++)if(cut[i])cout<<"first "<<i<<" number "<<cut[i]<<endl;
    }
};
static U salt[128]{};
template<int M> struct Same {
    static_assert(M>=4&&M<=13);
    static constexpr int rowcount=1<<(M-1);
    static constexpr int upper=(M+1)*M*(M-1)/12;
    // A row gives t negative triangles through the added vertex and t_i
    // negative triangles through that vertex and i.
    static inline U key(const Graph<M>& h,int r,int b,int &t,int &mx){
        U w=0;
        int total=0,q=0;
        mx=0;
        for(int i=0;i<M;i++){
            int a=pc(h.a[i]^r);
            if(r>>i&1)a=M-a;
            total+=a;q+=a*a;
            int v=h.d[i]+a;
            mx=max(mx,v);
            w+=salt[v];
        }
        t=total/2;
        (void)b;
        return w+Tree::mix(U(t)*65536+q);
    }
    static inline int eligible(const Graph<M>& h,int b,int *rows){
        int m=0;
#ifdef __AVX2__
        if constexpr(M>=6){
            __m256i hi=_mm256_set1_epi8((char)min(2*(upper-b),M*(M-1)));
            for(int j=0;j<rowcount;j+=32){
                __m256i total=_mm256_setzero_si256(),mx=_mm256_setzero_si256();
                Tree::Full::accumulate_rows<M>(h,j,total,mx);
                mx=_mm256_add_epi8(mx,mx);
                __m256i ok=_mm256_and_si256(_mm256_cmpeq_epi8(total,_mm256_max_epu8(mx,total)),
                                            _mm256_cmpeq_epi8(total,_mm256_min_epu8(total,hi)));
                for(uint32_t k=_mm256_movemask_epi8(ok);k;k&=k-1)
                    rows[m++]=(j+__builtin_ctz(k))*2;
            }
            return m;
        }
#endif
        for(int r=0;r<(1<<M);r+=2){
            int t,mx;
            key(h,r,b,t,mx);
            if(t>=mx&&t+b<=upper)rows[m++]=r;
        }
        return m;
    }
    static void compare(const Graph<M>& h,U lo,int hi,int x,int y,Counts& st){
        constexpr int n=M+1;
        int u=0,v=0,r=0,s=0;
        // Third- and fourth-length information is exact in the second step.
        for(int i=0;i<M;i++){
            int a=pc(h.a[i]^x),b=pc(h.a[i]^y);
            if(x>>i&1)a=M-a;
            if(y>>i&1)b=M-b;
            u+=a;v+=b;r+=a*a;s+=b*b;
        }
        if(u!=v||r!=s)return;
        st.check++;
        Test a(n,{lo,hi,x}),b(n,{lo,hi,y});
        if(a.iso(b)){++st.cut[0];return;}
        st.noniso++;
        auto d=a.shortkey(),e=b.shortkey();
        int k=min(n,7);
        for(int i=0;i<n;i++)for(int j=3;j<k;j++)if(d[i][j-3]!=e[i][j-3])k=j;
        if(k==7||k==n){
            st.slow++;
            auto p=a.evaluate(),q=b.evaluate();
            // Avoid reading unrepresented coordinates below 6 for very small n.
            if(n>=6){a.audit(p.second,d);b.audit(q.second,e);}
            k=n+1;
            for(int i=0;i<n;i++)for(int j=3;j<k;j++)
                if(p.second[i][j]!=q.second[i][j])k=j;
        }
        st.cut[k]++;
        if(k>=n||k>=10){
            #pragma omp critical
            cout<<"example "<<k<<" "<<n<<" "<<lo<<" "<<hi<<" "<<x<<" "<<y<<endl;
        }
    }
    static void examine(const Graph<M>& h,U lo,int hi,Counts& st,bool audit=false){
        int b=h.b3();
        ++st.parents;
        if((M+1)*b>(M-2)*upper||b+*max_element(h.d,h.d+M)>upper)return;
        st.tried+=rowcount;
        int rows[rowcount];
        int m=eligible(h,b,rows);
        if(audit){
            int j=0;
            for(int r=0;r<(1<<M);r+=2){
                int mx,t;
                key(h,r,b,t,mx);
                if(t>=mx&&t+b<=upper){
                    assert(j<m&&rows[j]==r);j++;
                }
            }
            assert(j==m);
        }
        if(!m)return;
        st.used++;
        st.raw+=m;
        if constexpr(M==12){
            Tree::Automorphisms aut;
            aut.compute(h);
            if(aut.n){
                int j=0;
                for(int i=0;i<m;i++)if(aut.keep(rows[i]))rows[j++]=rows[i];
                m=j;assert(m);
            }
        }
        st.kept+=m;
        if(m<2)return;
        constexpr int buckets=2*rowcount;
        short head[buckets],prev[rowcount];
        U codes[rowcount];
        fill(head,head+buckets,short(-1));
        for(int i=0;i<m;i++){
            int r=rows[i],t,mx;
            U w=codes[i]=key(h,r,b,t,mx);
            assert(t>=mx&&t+b<=upper);
            int z=w&(buckets-1);
            for(int j=head[z];j>=0;j=prev[j])if(w==codes[j]){
                st.tied++;
                compare(h,lo,hi,rows[j],r,st);
            }
            prev[i]=head[z];head[z]=short(i);
        }
    }
};
template<int M>void sweep(int threads,int step,int offset){
    vector<U> par;
    if constexpr(M>=11)par=Tree::parents11();else par=parents(M);
    const int lim=Same<M>::upper;
    vector<Counts> tally(threads);
    atomic<U> np{0};
    #pragma omp parallel for num_threads(threads) schedule(dynamic,16)
    for(int i=0;i<int(par.size());i++){
        if(Tree::mix(U(i)+714)%step!=U(offset))continue;
        int id=Tree::Full::worker();
        Counts& c=tally[id];
        if constexpr(M<=11){
            Graph<M> h(par[i]);
            Same<M>::examine(h,par[i],0,c,c.used<32);
        }else{
            static_assert(M==12);
            int high=lim*10/13;
            Graph<11> g(par[i]);
            if(12*g.b3()>9*high)continue;
            Tree::Row q[1024];
            int Q=Tree::Full::fast_expand(g,g.b3(),0,high,q);
            if(!Q)continue;
            unordered_multimap<U,U> checked;
            for(int j=0;j<Q;j++){
                U lo=par[i]|(U(q[j].r>>1)<<45);
                Graph<12> h(lo);
                U w=h.key();
                auto range=checked.equal_range(w);
                bool dup=false;
                for(auto it=range.first;it!=range.second;it++)
                    if(h.iso(Graph<12>(it->second))){dup=true;break;}
                if(dup)continue;
                checked.emplace(w,lo);
                Same<12>::examine(h,lo,0,c,c.used<32);
            }
        }
        U u=++np;
        if(u%20000==0||u==1000){
            #pragma omp critical
            cerr<<"root "<<u<<" time "<<sec()<<"s"<<endl;
        }
    }
    Counts total;
    for(const auto& x:tally)total.add(x);
    cout<<"n "<<M+1<<" divisor "<<step<<" residue "<<offset<<" roots "<<np<<endl;
    total.report();
    if(step==1){
        if(M==12)assert(total.parents==48629765);
        if(M==11)assert(total.parents==1182004);
    }
    cerr<<"done "<<M+1<<" "<<sec()<<"s"<<endl;
}
int main(int argc,char **argv){
    assert(argc>=3&&argc<=5);
    for(int i=0;i<128;i++)salt[i]=Tree::mix(i+153);
    int n=stoi(argv[1]),th=stoi(argv[2]),step=argc>3?stoi(argv[3]):1,offset=argc>4?stoi(argv[4]):0;
    assert(th>=1&&th<=32&&step>=1&&offset>=0&&offset<step);
    sec();
    if(n==12)sweep<11>(th,step,offset);
    else if(n==13)sweep<12>(th,step,offset);
    else {cerr<<"use 12 or 13 as order"<<endl;return 2;}
    cout<<"PASS"<<endl;
}
