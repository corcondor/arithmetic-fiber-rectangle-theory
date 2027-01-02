// Covers every signing on 12 and 13 vertices through the 11-vertex atlas.
// All decisions use exact integers. Build with C++17, optionally -fopenmp.
#include "../atlas/src/paths.hpp"
#include <cstdlib>
#include <set>
#include <tuple>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef NDEBUG
#error Keep assertions enabled
#endif
constexpr I ALL12=59740609, ALL13=710771275;
constexpr I HAN12=19958400, BOUND13=-81372505;
constexpr int FULL=2047;
inline int signAt(int r,int i){return 1-2*((r>>i)&1);}
template<int n> I count(I k){
    I x=1;
    for(int i=0;i<k;i++) x*=n-i;
    return x/(2*k);
}
template<int n> I tot(bool odd){
    I x=0;
    for(int k=3;k<=n;k++)if(!odd||(k&1))x+=count<n>(k);
    return x;
}

// A variable for the unordered pair of end labels. An equal pair denotes
// a singleton path. Subset sums evaluate all disjoint pairs of paths.
struct Index {
    int a[66],b[66],id[11][11],q[2048]={},r[2048]={},ids[2048][66];
    Index(){
        int e=0;
        for(int j=0;j<11;j++)for(int i=0;i<j;i++){
            id[i][j]=id[j][i]=e; a[e]=i;b[e]=j;e++;
        }
        for(int i=0;i<11;i++){
            id[i][i]=e;a[e]=b[e]=i;e++;
        }
        for(int s=1;s<=FULL;s++){
            for(int i=0;i<66;i++)
                if((s>>a[i]&1)&&(s>>b[i]&1))ids[s][r[s]++]=i;
            q[s]=pc(s)==1?1:r[s]-pc(s);
        }
    }
};
const Index ixp;
struct Tensor {
    int p[2048][66],z[2048][66];
    I h[55][55];
    I build(){
        const Index& t=ixp;
        for(int m=0;m<=FULL;m++){
            fill(z[m],z[m]+66,0);
            for(int i=0;i<t.q[m];i++){
                int e=t.ids[m][i];z[m][e]=p[m][e];
            }
        }
        for(int k=1;k<=FULL;k<<=1)
            for(int m=k;m<=FULL;m=(m+1)|k)
                for(int e=0;e<66;e++)z[m][e]+=z[m^k][e];
        I a[66][66]={};
        for(int m=1;m<FULL;m++){
            int comp=FULL^m;
            for(int i=0;i<t.q[m];i++){
                int e=t.ids[m][i];
                I w=p[m][e];
                if(!w)continue;
                for(int j=0;j<t.r[comp];j++){
                    int f=t.ids[comp][j];
                    a[e][f]+=w*z[comp][f];
                }
            }
        }
        I l=0;
        for(int i=0;i<55;i++)for(int j=0;j<55;j++){
            int u=t.a[i], v=t.b[i], w=t.a[j], x=t.b[j];
            h[i][j]=a[t.id[u][w]][t.id[v][x]]+a[t.id[u][x]][t.id[v][w]];
            l+=abs(h[i][j]);
        }
        return l;
    }
};

struct Summary {
    // Signed counts by endpoints over one old path and by support.
    int paths[11][11], ham[11][11], a[2048], b[2048];
    I C,L,T,Z;
    template<bool keep=false> void fill(const Graph<11>& g,Tensor* tensor=nullptr){
        C=L=T=Z=0;
        for(auto& row:paths) for(int& x:row)x=0;
        for(auto& row:ham) for(int& x:row)x=0;
        for(int& x:a)x=0;
        alignas(64) int d[1024][11];
        for(int h=0;h<11;h++){
            const int front=(1<<h)-1;
            a[1<<h]=1;
            if constexpr(keep) tensor->p[1<<h][ixp.id[h][h]]=1;
            for(int m=1;m<=1023;m++){
                int r=(m&front)|((m&~front)<<1), S=r|(1<<h);
                for(int q=r;q;q&=q-1){
                    const int v=low(q),t=r^(1<<v);
                    int w=0;
                    if(t==0)w=g.s(h,v);
                    else{
                        const int id=m^(1<<(v-(v>h)));
                        for(int u=t;u;u&=u-1){
                            int i=low(u);
                            w+=d[id][i]*g.s(i,v);
                        }
                    }
                    d[m][v]=w;
                    if(h<v){
                        a[S]+=2*abs(w);
                        paths[h][v]+=w;
                        if constexpr(keep) tensor->p[S][ixp.id[h][v]]=w;
                        if(m==1023)ham[h][v]=w;
                    }
                    if((m&front)==0 && t) C+=w*g.s(h,v);
                }
            }
        }
        assert((C&1)==0); C/=2;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++){
            L+=abs(paths[i][j]);
            T+=abs(ham[i][j]);
        }
        // Use a subset sum of absolute path weights, before pairing paths.
        copy(a,a+2048,b);
        for(int s=1;s<2048;s<<=1)
            for(int t=0;t<2048;t+=2*s)
                for(int i=t;i<t+s;i++) b[i+s]+=b[i];
        for(int m=1;m<FULL;m++)Z+=I(a[m])*b[FULL^m];
        assert(Z%2==0);
        Z/=2;
    }
    I bound()const{return C-4*L-11-Z;}
    I value(const int w[11][11],int r)const{
        I z=0;
        for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)
            z+=w[i][j]*signAt(r,i)*signAt(r,j);
        return z;
    }
};

struct Output {
    vector<pair<I,U>> all12,ham12;
    vector<U> test13;
    I check12=0,checkH=0;
    void add(const Output& t){
        check12+=t.check12;checkH+=t.checkH;
        all12.insert(all12.end(),t.all12.begin(),t.all12.end());
        ham12.insert(ham12.end(),t.ham12.begin(),t.ham12.end());
        test13.insert(test13.end(),t.test13.begin(),t.test13.end());
    }
};

I signed12(U g){auto v=direct<12>(g);return ALL12-2*accumulate(v.begin(),v.end(),I(0));}
void report(const char *tag, vector<pair<I,U>>& v, I total,bool tour) {
    sort(v.begin(),v.end());
    if(v.empty())return;
    I best=v[0].first;
    map<U,vector<U>> seen;
    long long types=0,hit=0;
    for(auto [score,u]:v){
        if(score!=best)break;
        hit++;
        Graph<12> g(u);
        auto& items=seen[g.key()];
        bool fresh=true;
        for(U z:items)if(g.iso(Graph<12>(z))){fresh=false;break;}
        if(!fresh)continue;
        items.push_back(u);types++;
        auto vec=direct<12>(u);
        I obj=tour?vec.back():accumulate(vec.begin(),vec.end(),I(0));
        assert(total-2*obj==score);
        if(types<11){
            cout<<tag<<" winner "<<u<<" ncv";
            print_vec(vec);cout<<endl;
        }
    }
    cout<<tag<<" maximum "<<(total-best)/2<<" classes "<<types<<" extensions "<<hit<<endl;
}

struct Fine {
    I survivors=0,rows=0,hits=0,eq=0,fail=0,checked=0;
    void add(const Fine& x){
        survivors+=x.survivors;rows+=x.rows;hits+=x.hits;
        eq+=x.eq;fail+=x.fail;checked+=x.checked;
    }
    void check(U root,Tensor& f,bool force){
        Summary p;
        p.fill<true>(Graph<11>(root),&f);
        const I l=f.build();
        assert(l<=p.Z);
        for(int i=0;i<55;i++)
            assert(f.z[FULL][i]==p.paths[ixp.a[i]][ixp.b[i]]);
        const bool retain=p.C-4*p.L-11-l<=BOUND13;
        survivors+=retain;
        if(!retain&&!force)return;
        for(int r=0;r<2048;r+=2){
            bool sample=force && (r==0||r==422||r==2046);
            if(!retain&&!sample)continue;
            I c=p.C+p.value(p.paths,r),w[66];
            for(int i=0;i<55;i++)w[i]=f.z[FULL][i];
            for(int j=0;j<55;j++){
                const int sign=signAt(r,ixp.a[j])*signAt(r,ixp.b[j]);
                for(int i=0;i<55;i++)w[i]+=sign*f.h[j][i];
            }
            for(int i=0;i<11;i++){
                w[55+i]=0;
                for(int j=0;j<11;j++)
                    w[55+i]+=signAt(r,j)*f.z[FULL][ixp.id[i][j]];
            }
            I lower=c;
            for(I x:w)lower-=abs(x);
            assert(lower>=p.C-4*p.L-11-l);
            bool use=lower<=BOUND13;
            rows+=use;
            if(!use&&!sample)continue;
            U g=root|(U(r>>1)<<45);
            for(int s=0;s<4096;s+=2){
                bool verify=sample && (s==0||s==2134||s==4094);
                if(!use&&!verify) continue;
                I x=c;
                for(int i=0;i<66;i++){
                    const int a=ixp.a[i],b=i<55?ixp.b[i]:11;
                    x+=w[i]*signAt(s,a)*signAt(s,b);
                }
                assert(x>=lower);
                bool win=x<=BOUND13;
                if(verify || win){
                    Graph<13> z(0);
                    Graph<12> b(g);
                    for(int j=0;j<12;j++)z.a[j]=b.a[j]|(((s>>j)&1)<<12);
                    z.a[12]=s;
                    auto nc=direct_graph<13>(z);
                    assert(x==ALL13-2*accumulate(nc.begin(),nc.end(),I(0)));
                    checked++;
                    if(win){
                        hits++;
                        if(nc[0]==286 && x==BOUND13)eq++;
                        else{
                            fail++;
                            #pragma omp critical
                            cerr<<"counterexample "<<root<<" "<<r<<" "<<s<<" signed "<<x<<endl;
                        }
                    }
                }
            }
        }
    }
};

int main(int argc,char**argv){
    int limit=argc>=2?atoi(argv[1]):0, threads=argc>=3?atoi(argv[2]):2;
    assert(tot<12>(false)==ALL12 && tot<13>(false)==ALL13 && count<12>(12)==HAN12);
    assert(ALL13-2*tot<13>(true)==BOUND13);
    assert(threads>=1);
    U x=(U(1)<<55)-1;
    const U astar=x^(U(31)<<45);
    U pairStar=(U(31)<<36)|(U(31)<<45);
    const I cutoff=min(signed12(astar),signed12(pairStar));
    const I cutoffH=HAN12-2*I(direct<12>(astar).back());
    cout<<"candidate 12 all "<<(ALL12-signed12(astar))/2<<" and "<<(ALL12-signed12(pairStar))/2
        <<" tour "<<(HAN12-cutoffH)/2<<" odd 13 "<<(ALL13-BOUND13)/2<<endl;
    auto v=parents(11);
    if(limit>0&&limit<int(v.size()))v.resize(limit);
    vector<Output> all(threads);
    #pragma omp parallel for schedule(dynamic,64) num_threads(threads)
    for(int i=0;i<int(v.size());i++){
        int tid=0;
#ifdef _OPENMP
        tid=omp_get_thread_num();
#endif
        if(i%50000==0)cerr<<i<<" roots at "<<sec()<<" seconds\n";
        auto& out=all[tid];
        Graph<11> g(v[i]);
        Summary z;
        z.fill(g);
        bool test=z.C-z.L<=cutoff, tt=-z.T<=cutoffH;
        if(test)out.check12++;
        if(tt)out.checkH++;
        if(test||tt||i%100003==0)for(int r=0;r<2048;r+=2){
            U u=v[i]|(U(r>>1)<<45);
            I c=z.C+z.value(z.paths,r),h=z.value(z.ham,r);
            if(i%100003==0 && r%342==0){
                auto w=direct<12>(u);
                assert(c==ALL12-2*accumulate(w.begin(),w.end(),I(0)));
                assert(h==HAN12-2*I(w.back()));
            }
            if(c<=cutoff)out.all12.emplace_back(c,u);
            if(h<=cutoffH)out.ham12.emplace_back(h,u);
        }
        if(z.bound()<=BOUND13)out.test13.push_back(v[i]);
    }
    Output t;
    for(const auto& z:all)t.add(z);
    cout<<"roots "<<v.size()<<" retained 12 all "<<t.check12<<" tour "<<t.checkH
        <<" 13 coarse "<<t.test13.size()<<endl;
    report("all12",t.all12,ALL12,false);
    report("ham12",t.ham12,HAN12,true);
    sort(t.test13.begin(),t.test13.end());
    cerr<<"coarse elapsed "<<sec()<<endl;
    auto candidates=t.test13;
    // Test some rejected cases too, keeping published counts separate.
    vector<Fine> q(threads);
    #pragma omp parallel num_threads(threads)
    {
        int tid=0;
#ifdef _OPENMP
        tid=omp_get_thread_num();
#endif
        auto tensor=new Tensor;
        #pragma omp for schedule(dynamic,4)
        for(int i=0;i<int(candidates.size());i++)
            q[tid].check(candidates[i],*tensor,i%211==0);
        delete tensor;
    }
    Fine result;
    for(const auto& x:q)result.add(x);
    Fine probe;
    auto tensor=new Tensor;
    for(size_t i=0;i<v.size();i+=100003){
        Summary p;p.fill(Graph<11>(v[i]));
        if(p.bound()>BOUND13)probe.check(v[i],*tensor,true);
    }
    delete tensor;
    assert(probe.hits==0);
    cout<<"13 retained "<<result.survivors<<" rows "<<result.rows
        <<" hits "<<result.hits<<" antibalanced "<<result.eq
        <<" other "<<result.fail<<" direct "<<result.checked+probe.checked<<endl;
    if(limit==0)assert(result.eq==1);
    cerr<<"total seconds "<<sec()<<endl;
}
