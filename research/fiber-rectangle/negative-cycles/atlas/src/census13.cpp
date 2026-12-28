// Exact histogram of K_13. Run parents, profile13 and then sweep13.py.
// This census uses a stricter invariant tie-break, but retains all exact ties.
// No assumed randomness of the signature or of its high 38 bits is needed.
#include "short13.hpp"
using namespace Tree;
using namespace Tree::Full;
using V=array<int,11>;
struct Collector{
    KeySelection& selector;
    vector<Candidate13> matches;
    atomic<U> next{0};
    Collector(KeySelection& s):selector(s),matches(s.hits){}
    void operator()(int,U val,U id,int t){
        if(selector.keep(val,t)){
            U p=next.fetch_add(1,memory_order_relaxed);
            if(p>=matches.size())abort();
            matches[p]={val,id};
        }
    }
};
struct Tally {
    U duplicate[144]={},recomputed=0,many_raw=0;
    map<int,U> hist[144];
    void add(const Tally& a){
        recomputed+=a.recomputed;many_raw+=a.many_raw;
        for(int t=0;t<=143;t++){
            duplicate[t]+=a.duplicate[t];
            for(auto [m,n]:a.hist[t])hist[t][m]+=n;
        }
    }
    void report(const Sweep& x,int L,int H,int step)const{
        U classes=0,distinct=0,dups=0;
        map<int,U> f;
        cout<<"same full signature groups "<<many_raw<<" exact recomputations "<<recomputed<<endl;
        for(int t=L;t<=H;t++){
            int w=1+(t<143);
            U I=x.cnt[t]-duplicate[t],single=I;
            dups+=w*duplicate[t];classes+=w*I;
            if(!x.cnt[t])continue;
            for(auto [m,n]:hist[t]){
                assert(n>0&&m>=2&&single>=n*m);single-=n*m;f[m]+=w*n;distinct+=w*n;
            }
            cout<<"b "<<t<<" raw "<<x.cnt[t]<<" dup "<<duplicate[t]<<" I "<<I<<" hist 1:"<<single;
            for(auto [m,n]:hist[t])cout<<" "<<m<<":"<<n;
            cout<<"\n";
            f[1]+=w*single;distinct+=w*single;
        }
        U check=0;
        cout<<"histogram";for(auto [m,n]:f){cout<<" "<<m<<":"<<n;check+=m*n;}
        cout<<endl;
        assert(check==classes&&x.classes==classes+dups);
        if(step==1&&L==0&&H==143)assert(classes==12886193064ULL);
        else cout<<"RESTRICTED RUN\n";
        cout<<"range "<<L<<".."<<H<<" I="<<classes<<" V="<<distinct<<" M="<<(f.empty()?0:f.rbegin()->first)
            <<" deficit="<<(classes-distinct)<<" weighted duplicates="<<dups<<endl;
    }
};
static void exact(const vector<U>& par,const vector<Candidate13>& c,const Sweep& x,
                  int L,int H,int step,int threads){
    // Scan whole runs of equal 64-bit signatures. Recover every graph and test
    // switching isomorphism on the triangles through one root. Recompute each
    // surviving graph's NCV if there are at least two different classes.
    string file="collisions_13_"+to_string(L)+"_"+to_string(H)+(step==1?"":"_d"+to_string(step))+".txt";
    ofstream out(file);if(!out)throw runtime_error("output open failed");
    vector<Tally> partial(threads);
    constexpr I CHUNK=16384;
    I size=c.size(),chunks=(size+CHUNK-1)/CHUNK;
    #pragma omp parallel for ordered schedule(dynamic,1) num_threads(threads)
    for(I z=0;z<chunks;z++){
        Tally& q=partial[worker()];
        ostringstream lines;
        vector<U> ids;
        I i=z*CHUNK,last=min(size,i+CHUNK);
        while(i<last&&i&&c[i].hash==c[i-1].hash)i++;
        while(i<last){
            I j=i+1;while(j<size&&c[j].hash==c[i].hash)j++;
            if(j>i+1){
                q.many_raw++;
                ids.clear();
                for(I a=i;a<j;a++){
                    auto g=graph13(c[a].id,par);
                    int b=g.b3();assert(L<=b&&b<=H);
                    bool dup=false;
                    for(U prev:ids)if(g.iso(graph13(prev,par))){dup=true;break;}
                    if(dup)q.duplicate[b]++;else ids.push_back(c[a].id);
                }
                if(ids.size()>1){
                    map<V,vector<U>> exact;
                    for(U id:ids){
                        auto g=graph13(id,par);
                        auto a=direct_graph(g);
                        q.recomputed++;
                        assert(a[0]==g.b3()&&mix(from_vector(a))==c[i].hash);
                        exact[a].push_back(id);
                    }
                    for(auto& e:exact)if(e.second.size()>=2){
                        q.hist[e.first[0]][int(e.second.size())]++;
                        lines<<e.second.size();print_vec(e.first,lines);
                        for(U id:e.second)lines<<" "<<graph12(id,par)<<","<<r13(id);
                        lines<<"\n";
                    }
                }
            }
            i=j;
        }
        #pragma omp ordered
        {out<<lines.str();}
    }
    out.close();if(!out)throw runtime_error("output write failed");
    Tally all;
    for(auto &a:partial)all.add(a);
    all.report(x,L,H,step);
}
static void collect(const vector<U>& roots,int threads,int step,int L,int H,const vector<int>& ends){
    vector<Candidate13> c;
    Sweep x;
    {
        KeySelection selection(L,H,step,ends);
        Collector sink(selection);
        x=scan<true>(roots,L,H,threads,step,sink);
        x.report(L,H);
        selection.check(x);assert(sink.next==selection.hits);
        c.swap(sink.matches);
    }
    sort(c.begin(),c.end(),[](const Candidate13& x,const Candidate13& y){
        return x.hash==y.hash?x.id<y.id:x.hash<y.hash;
    });
    cerr<<"sort complete "<<c.size()<<" in cumulative "<<sec()<<" s"<<endl;
    exact(roots,c,x,L,H,step,threads);
    cerr<<"all exact comparisons done "<<sec()<<" s"<<endl;
}
int main(int argc,char**argv){
    sec();
    if(argc<7){
        cerr<<"census13 record THREADS DIVISOR L H ROWS\n"
            <<"census13 collect THREADS DIVISOR L H END1 ... H\n";
        return 2;
    }
    auto roots=parents11();
    int threads=atoi(argv[2]),step=atoi(argv[3]),L=atoi(argv[4]),H=atoi(argv[5]);
    assert(L>=0&&L<=H&&H<=143&&threads>=1&&step>=1);
    cout<<"mode "<<argv[1]<<" range "<<L<<".."<<H<<" divisor "<<step<<endl;
    if(string(argv[1])=="record"){
        assert(argc==7);
        record(roots,threads,step,L,H,stoull(argv[6]));
    }else if(string(argv[1])=="collect"){
        vector<int> ends;
        for(int i=6;i<argc;i++)ends.push_back(atoi(argv[i]));
        collect(roots,threads,step,L,H,ends);
    }else return 2;
}
