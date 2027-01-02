// Exact projections of the negative-cycle vector of K_n.
// For each dimension, compare shortest lengths and (triangles + longest).
// c++ -std=c++17 -O3 -fopenmp prefix.cpp -o prefix
// Run in a directory containing s11.bin from parents.cpp.
#include "row13.hpp"
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace Tree;
using namespace Tree::Full;

struct Stats {
    U classes=0, vectors=0, largest=0, nonunique=0, pairs=0;
    void add(U number, U copies) {
        if(!number)return;
        classes+=number*copies;
        vectors+=copies;
        largest=max(largest,number);
        if(number>1)nonunique+=number*copies;
        pairs+=number*(number-1)/2*copies;
    }
};
template<int N>
struct Observation {
    array<int,N-2> value;
    U graph;
    bool operator<(const Observation& a)const{return value<a.value;}
};
template<int N>
struct Summary {
    Stats s[2][N-2];
    // Lexicographic sorting lets all prefix statistics be updated in one scan.
    void add(Observation<N>* a, U count) {
        for(int kind=0;kind<2;kind++){
            if(kind==1){
                for(U i=0;i<count;i++)reverse(a[i].value.begin()+1,a[i].value.end());
                sort(a,a+count);
            }
            U start[N-2]={};
            for(U i=1;i<=count;i++){
                int j=0;
                if(i<count)while(j<N-2&&a[i-1].value[j]==a[i].value[j])j++;
                U wt=(N==12&&a[i-1].value[0]<110)?2:1;
                for(;j<N-2;j++){
                    s[kind][j].add(i-start[j],wt);
                    start[j]=i;
                }
            }
        }
    }
    void output(U expected,U vectors,U max_m) {
        for(int kind=0;kind<2;kind++){
            for(int j=0;j<N-2;j++){
                Stats h=s[kind][j];
                assert(h.classes==expected);
                if(j==N-3)assert(h.vectors==vectors&&h.largest==max_m);
                if(j>0){
                    auto prev=s[kind][j-1];
                    assert(h.vectors>=prev.vectors&&h.largest<=prev.largest);
                    assert(h.nonunique<=prev.nonunique&&h.pairs<=prev.pairs);
                }
                if(kind==1&&(!j||j==N-3)){
                    auto p=s[0][j];
                    assert(h.vectors==p.vectors&&h.nonunique==p.nonunique&&h.pairs==p.pairs);
                }
                cout<<N<<" "<<(kind?"long":"short")<<" "<<j+1<<" 3";
                for(int t=1;t<=j;t++)cout<<","<<(kind?N-t+1:t+3);
                cout<<" "<<h.classes<<" "<<h.vectors<<" "<<h.largest<<" "
                    <<h.nonunique<<" "<<h.pairs<<"\n";
            }
        }
        cout.flush();
    }
};

template<int N>
void small(const vector<U>& graphs,U v,U m) {
    vector<Observation<N>> a(graphs.size());
    U mask=(U(1)<<ix(N-1))-1, prev=~U(0);
    Paths<N-1> paths;
    for(U i=0;i<graphs.size();i++){
        U g=graphs[i], parent=g&mask;
        if(parent!=prev){
            paths={};paths.compute(Graph<N-1>(parent));prev=parent;
        }
        a[i]={paths.ncv(int(g>>ix(N-1))<<1),g};
    }
    sort(a.begin(),a.end());
    Summary<N> t;
    t.add(a.data(),a.size()); t.output(graphs.size(),v,m);
}

void twelve(const vector<U>& par,int threads) {
    constexpr U cap=14000000;
    unique_ptr<Observation<12>[]> a(new Observation<12>[cap]);
    Summary<12> result;
    int L=0;
    for(int H:{98,100,102,104,106,108,110}){
        atomic<U> next{0};
        #pragma omp parallel for schedule(dynamic,32) num_threads(threads)
        for(int i=0;i<int(par.size());i++){
            Graph<11> g(par[i]);
            int b=g.b3();
            if(12*b>9*H||b+55<L)continue;
            Row rows[1024];
            int n=fast_expand(g,b,L,H,rows);
            if(!n)continue;
            // Retain one representative per parent extension orbit before
            // reserving memory. Different parents are compared after sorting.
            unordered_multimap<U,U> local;
            int keep=0;
            for(int j=0;j<n;j++){
                U u=par[i]|(U(rows[j].r>>1)<<45);
                Graph<12> h(u);
                U key=h.key();
                auto range=local.equal_range(key);
                bool dupe=false;
                for(auto it=range.first;it!=range.second;it++)
                    if(h.iso(Graph<12>(it->second))){dupe=true;break;}
                if(!dupe){local.emplace(key,u);rows[keep++]=rows[j];}
            }
            n=keep;
            Paths<11> paths;
            paths.compute(g);
            U pos=next.fetch_add(n,memory_order_relaxed);
            if(pos+n>cap){cerr<<"Capacity exceeded in "<<L<<".."<<H<<endl;abort();}
            for(int j=0;j<n;j++){
                int y=rows[j].r;
                U graph=par[i]|(U(y>>1)<<45);
                a[pos+j]={paths.ncv(y),graph};
                assert(a[pos+j].value[0]==rows[j].t);
            }
        }
        U n=next.load(), out=0;
        cerr<<"b3 "<<L<<".."<<H<<" raw "<<n<<" elapsed "<<sec()<<endl;
        sort(a.get(),a.get()+n);
        for(U i=0;i<n;){
            U j=i+1;
            while(j<n&&a[j].value==a[i].value)j++;
            const U start=out;
            for(U k=i;k<j;k++){
                bool dupe=false;
                for(U z=start;z<out;z++){
                    if(Graph<12>(a[k].graph).iso(Graph<12>(a[z].graph))){dupe=true;break;}
                }
                if(!dupe)a[out++]=a[k];
            }
            i=j;
        }
        U before=result.s[0][0].classes;
        result.add(a.get(),out);
        cerr<<"reduced "<<out<<" weighted "<<result.s[0][0].classes-before<<" elapsed "<<sec()<<endl;
        L=H+1;
    }
    result.output(87723296,87684615,5);
}

int main(int argc,char** argv){
    int threads=argc>1?atoi(argv[1]):4;
    assert(threads>=1);
    sec();
    cout<<"n mode dimension lengths I V M nonunique_classes unordered_pairs"<<endl;
    if(argc<=2||string(argv[2])!="12"){
        auto g=parents(7);
        small<7>(g,54,1);
        g=grow<8>(g,243); small<8>(g,233,3);
        g=grow<9>(g,2038); small<9>(g,2016,2);
        g=grow<10>(g,33120); small<10>(g,32593,6);
        g=grow<11>(g,1182004); small<11>(g,1179418,3);
    }
    if(argc<=2||string(argv[2])!="small")twelve(parents11(),threads);
    cerr<<"PASS elapsed "<<sec()<<endl;
}
