// Direct prefix-only comparison of unlabelled vertex-deleted NCV decks.
// g++ -O3 -march=native -std=c++17 -fopenmp card_prefix.cpp -o card_prefix
// ./card_prefix 12 4    or   ./card_prefix 13 4 [first_b3 last_b3]
// Run where the complete 11-vertex list s11.bin is available.
// No subsequent lengths are part of the sieve. Hash ties cost time only.
#include "stream13.hpp"
#define NCV_CARDS_LIBRARY
#include "check_cards.cpp"
#include <limits>
#include <tuple>
using namespace std;
using Tree::mix;
using Tree::Full::worker;
struct Item{
    U key;
    U code;
    bool operator<(const Item& x)const{return tie(key,code)<tie(x.key,x.code);}
};
struct Tot{
    U reps=0,classes=0,pairs=0,groups=0,attempts=0,maximum=0,used=0,kept=0;
    U tied=0,dp=0;
    array<U,16> hist{};
    array<pair<Code,Code>,16> sample{};
    void add(const Tot& x){
        reps+=x.reps;classes+=x.classes;pairs+=x.pairs;groups+=x.groups;
        attempts+=x.attempts;maximum+=x.maximum;kept+=x.kept;used+=x.used;
        tied+=x.tied;dp+=x.dp;
        for(int i=0;i<16;i++){
            if(!hist[i])sample[i]=x.sample[i];
            hist[i]+=x.hist[i];
        }
    }
    void report(int n,int s)const{
        cout<<"order "<<n<<" prefix "<<s<<" parents "<<reps<<" weighted "<<classes
            <<" pairs "<<pairs<<" hashes "<<groups<<" attempts "<<attempts
            <<" maximum "<<maximum<<" used "<<used<<" kept "<<kept
            <<" tied "<<tied<<" dp "<<dp<<endl;
        assert(accumulate(hist.begin(),hist.end(),U(0))==tied);
        for(int k=0;k<16;k++)if(hist[k]){
            const auto& [a,b]=sample[k];
            cout<<"first "<<k<<" count "<<hist[k]<<" example "<<a.lo<<" "<<a.star<<" "<<b.lo<<" "<<b.star<<endl;
        }
    }
};
template<int N>
void exact(Code x,Code y,Tot& st){
    st.tied++;
    Test a(N,x),b(N,y);
    int k=0;
    if(!a.iso(b)){
        auto p=a.shortkey(),q=b.shortkey();
        k=7;
        for(int i=0;i<N;i++)for(int j=3;j<k;j++)if(p[i][j-3]!=q[i][j-3])k=j;
        if(k==7){
            st.dp++;
            auto r=a.evaluate(),s=b.evaluate();
            a.audit(r.second,p);b.audit(s.second,q);
            k=N+1;
            for(int i=0;i<N;i++)for(int j=3;j<k;j++)
                if(r.second[i][j]!=s.second[i][j])k=j;
        }
    }
    if(st.hist[k]++==0)st.sample[k]={x,y};
}
// For an old vertex i, c_ij increases by delta_ij in the extension.
// v4_i = sum c_ij(m-1-c_ij), including the new incident edge.
// The change per old neighbour is delta_ij*(m-2-2*c_ij).
template<int M>
struct Eval{
    int init[M]{};
    int table[M][2][64]{};
    const Graph<M>& g;
    static constexpr int upper=(M+1)*M*(M-1)/12;
    static constexpr int lim=1<<(M-1);
    explicit Eval(const Graph<M>& h):g(h){
        for(int i=0;i<M;i++){
            int w[12]{};
            for(int j=0;j<M;j++)if(i!=j){
                int c=pc(g.a[i]^g.a[j]);
                if(g.a[i]>>j&1)c=M-c;
                init[i]+=c*(M-1-c);
                w[j]=M-2-2*c;
            }
            for(int j=0;j<2;j++)
                for(int v=1;v<64;v++)
                    table[i][j][v]=table[i][j][v&(v-1)]+w[j*6+low(v)];
        }
    }
    static inline U colour(int deg,int v){
        U z=U(deg*1024+v+23)*0x9e3779b97f4a7c15ULL;
        z^=z>>31;z*=0xbf58476d1ce4e5b9ULL;
        return z^(z>>29);
    }
    // Include the distinguished vertex and all colours. Among vertices of
    // maximum triangle degree use a maximum incident four-cycle count.
    inline bool signature(int r,U& code,bool audit=false,U parent=0)const{
        U sum=0;
        int w=0,t=0,maxpair=0;
        for(int i=0;i<M;i++){
            int z=(g.a[i]^r)^(-((r>>i)&1)&((1<<M)-1));
            int a=pc(z),v=a*(M-1-a);
            w+=v;t+=a;
            int count=init[i]+v+table[i][0][z&63]+table[i][1][z>>6];
            int deg=g.d[i]+a;
            sum+=colour(deg,count);
            maxpair=max(maxpair,deg*1024+count);
        }
        t/=2;
        code=sum+mix(U(1024*t+w+131));
        if(audit){
            Test test(M+1,{parent,0,r});
            auto val=test.shortkey();
            U verify=0;
            for(int i=0;i<=M;i++)verify+=colour(val[i][0],val[i][1]);
            assert(verify==sum+colour(t,w)&&test.d[M]==t);
            assert((maxpair<=1024*t+w)==(val[M][0]==t&&val[M][1]==w));
        }
        return maxpair<=1024*t+w;
    }
    static int rows(const Graph<M>& g,int b,int *list,bool audit){
        int j=0;
#ifdef __AVX2__
        __m256i hi=_mm256_set1_epi8((char)min(2*(upper-b),M*(M-1)));
        for(int k=0;k<lim;k+=32){
            __m256i sum=_mm256_setzero_si256(),mx=_mm256_setzero_si256();
            Tree::Full::accumulate_rows<M>(g,k,sum,mx);
            mx=_mm256_add_epi8(mx,mx);
            __m256i yes=_mm256_and_si256(_mm256_cmpeq_epi8(sum,_mm256_max_epu8(mx,sum)),
                                          _mm256_cmpeq_epi8(sum,_mm256_min_epu8(hi,sum)));
            for(uint32_t bits=_mm256_movemask_epi8(yes);bits;bits&=bits-1)
                list[j++]=2*(k+__builtin_ctz(bits));
        }
        if(!audit)return j;
#endif
        (void)audit;
        int cnt=0;
        for(int r=0;r<(1<<M);r+=2){
            int t=0,mx=0;
            for(int i=0;i<M;i++){
                int c=pc(r^g.a[i]);
                if(r>>i&1)c=M-c;
                t+=c;mx=max(mx,g.d[i]+c);
            }
            if(t/2>=mx&&t/2+b<=upper){
#ifdef __AVX2__
                assert(cnt<j&&list[cnt]==r);
#else
                list[j++]=r;
#endif
                cnt++;
            }
        }
        assert(j==cnt);return j;
    }
};
struct HashRows{
    struct Entry{U key,graph;int r,next;};
    vector<Entry> data;
    vector<int> first;
    void init(int k,int M){
        int cap=1;
        while(cap<k*(1<<(M-2)))cap*=2;
        first.assign(cap,-1);data.clear();
    }
    template<int N>
    void enter(U graph,int r,U w,Tot& info){
        int& i=first[w&(first.size()-1)];
        for(int j=i;j!=-1;j=data[j].next){
            const auto& z=data[j];
            if(w!=z.key)continue;
            exact<N>({z.graph,0,z.r},{graph,0,r},info);
        }
        int next=i;i=(int)data.size();
        data.push_back({w,graph,r,next});
    }
};
template<int M>
void group(Item *a,int len,Tot& st,HashRows& work){
    constexpr int N=M+1,upper=Eval<M>::upper;
    st.groups++;
    int size=0;
    // Strong parent tie rules can leave copies under different deletions.
    for(int i=0;i<len;i++){
        Graph<M> h(a[i].code);
        bool dup=false;
        for(int j=0;j<size;j++)if(h.iso(Graph<M>(a[j].code))){dup=true;break;}
        if(!dup)a[size++].code=a[i].code;
    }
    work.init(size,M);
    st.reps+=size;
    int b=Graph<M>(a[0].code).b3();
    int wt=(M==12&&b<110)?2:1;
    st.classes+=size*wt;
    st.pairs+=U(size)*(size-1)/2*wt;
    for(int l=0;l<size;l++){
        U parent=a[l].code;
        Graph<M> h(parent);
        int B=h.b3();
        if(N*B>(M-2)*upper||B+*max_element(h.d,h.d+M)>upper)continue;
        int list[1<<(M-1)];
        st.attempts+=1<<(M-1);
        int t=Eval<M>::rows(h,B,list,st.used<24);
        if(!t)continue;
        st.maximum+=t;
        st.used++;
        if constexpr(M==12){
            Tree::Automorphisms aut;
            aut.compute(h);
            if(aut.n){
                int j=0;for(int i=0;i<t;i++)if(aut.keep(list[i]))list[j++]=list[i];
                t=j;assert(t>0);
            }
        }
        Eval<M> calc(h);
        for(int i=0;i<t;i++){
            int r=list[i];U w;
            if(!calc.signature(r,w,st.used<=24&&i<20,parent))continue;
            st.kept++;
            work.enter<N>(parent,r,w,st);
        }
    }
}
template<int M>
Tot compare(Item *a,int n,int threads){
    sort(a,a+n);
    cerr<<"sorted "<<n<<" records in cumulative "<<sec()<<"s"<<endl;
    vector<Tot> totals(threads);
    vector<HashRows> work(threads);
    atomic<int> batches{0};
    #pragma omp parallel for num_threads(threads) schedule(dynamic,1)
    for(int j=0;j<n;j+=512){
        int id=worker(),end=min(n,j+512);
        for(int i=j;i<end;){
            if(i&&a[i-1].key==a[i].key){i++;continue;}
            int k=i+1;
            while(k<n&&a[k].key==a[i].key)k++;
            group<M>(a+i,k-i,totals[id],work[id]);
            i=k;
        }
        int done=++batches;
        if(!(done%2048)) {
            #pragma omp critical
            cerr<<"blocks "<<done<<"/"<<(n+511)/512<<" time "<<sec()<<"s"<<endl;
        }
    }
    Tot t;for(auto& x:totals)t.add(x);
    return t;
}
template<int S,class A>
U digest(const A& val){
    U key=0;
    for(int i=0;i<S-2;i++)key=mix(key+val[i]+41);
    // Separate triangle strata exactly. Within one, an accidental
    // hash tie adds comparisons and cannot suppress a valid pair.
    return (key<<8)|U(val[0]);
}
void order12(const vector<U>& par,int threads){
    int n=int(par.size());
    vector<Item> v(n);
    #pragma omp parallel for num_threads(threads) schedule(dynamic,128)
    for(int i=0;i<n;i++){
        auto vec=direct<11>(par[i]);
        v[i]={digest<8>(vec),par[i]};
    }
    auto st=compare<11>(v.data(),n,threads);
    st.report(12,8);
    assert(st.reps==1182004&&st.classes==1182004&&st.pairs==322750);
}
Tot order13(const vector<U>& par,int threads,int L,int H){
    // Each interval used below has fewer than 10 million records.
    // Allocation is independent of the number of 13-vertex classes.
    constexpr int cap=10400000;
    unique_ptr<Item[]> a(new Item[cap]);
    atomic<int> next{0};
    cerr<<"starting "<<L<<".."<<H<<" at "<<sec()<<"s"<<endl;
    #pragma omp parallel for num_threads(threads) schedule(dynamic,16)
    for(int i=0;i<int(par.size());i++){
        Graph<11> g(par[i]);
        int b=g.b3();
        if(12*b>9*H||b+55<L)continue;
        Tree::Row q[1024];int Q=Tree::Full::fast_expand(g,b,L,H,q);
        if(!Q)continue;
        unordered_multimap<U,U> checked;
        int K=0;
        for(int j=0;j<Q;j++){
            U lo=par[i]|(U(q[j].r>>1)<<45);
            Graph<12> h(lo);
            U w=h.key();bool dup=false;
            auto range=checked.equal_range(w);
            for(auto it=range.first;it!=range.second;it++)
                if(h.iso(Graph<12>(it->second))){dup=true;break;}
            if(!dup){checked.emplace(w,lo);q[K++]=q[j];}
        }
        Paths<11> p;p.compute(g);
        int pos=next.fetch_add(K);assert(pos+K<=cap);
        for(int j=0;j<K;j++){
            U lo=par[i]|(U(q[j].r>>1)<<45);
            auto val=p.ncv(q[j].r);assert(val[0]==q[j].t);
            a[pos+j]={digest<9>(val),lo};
        }
    }
    Tot t=compare<12>(a.get(),next.load(),threads);
    cout<<"segment "<<L<<" "<<H<<endl;
    t.report(13,9);return t;
}
int main(int argc,char **argv){
    assert(argc==3||argc==5);sec();
    int n=stoi(argv[1]),threads=stoi(argv[2]);
    assert((n==12||n==13)&&threads>=1&&threads<=32);
    auto par=Tree::parents11();
    if(n==12){
        assert(argc==3);
        order12(par,threads);
    }else if(argc==5){
        int l=stoi(argv[3]),h=stoi(argv[4]);
        assert(l>=0&&l<=h&&h<=110);
        order13(par,threads,l,h);
    }else{
        Tot info;
        int l=0;
        for(int h:{98,102,104,106,108,110}){
            info.add(order13(par,threads,l,h));l=h+1;
        }
        cout<<"combined"<<endl;
        info.report(13,9);
        assert(info.reps==48627097);
        assert(info.classes==87723296&&info.pairs==19493209);
    }
    cerr<<"done in "<<sec()<<"s"<<endl;
    cout<<"PASS"<<endl;
}
