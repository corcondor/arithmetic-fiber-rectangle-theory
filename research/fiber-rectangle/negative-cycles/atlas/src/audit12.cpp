// Cross-check of the K_12 census. Shares representative parents and graph helpers,
// uses maximum degree, an exact lexicographic tie rule, and hashes AFTER evaluating
// every coordinate. Independent check on all multiply attained vectors.
// Inputs: s11.bin, collisions_12_0_110.txt, in the current working directory.
#include "paths.hpp"
#include <atomic>
#include <memory>
#include <sstream>
#ifdef _OPENMP
#include <omp.h>
#endif
using V = array<int,10>;
struct Entry {
    U bin, g;
    bool operator<(const Entry& o)const{return bin<o.bin;}
};
inline U fingerprint(const V& v){
    U h=14695981039346656037ULL;
    for(int i=9;i>=0;i--) h=(h^U(v[i]))*1099511628211ULL;
    return h;
}
int main(int argc,char**argv){
    sec();
    int threads=argc>1?atoi(argv[1]):3;
    vector<U> pars(1182004);
    ifstream f("s11.bin",ios::binary);
    f.read((char*)pars.data(),pars.size()*sizeof(U));
    assert(f.gcount()==I(pars.size()*sizeof(U)));
    const U cap=57000000;
    unique_ptr<Entry[]> all(new Entry[cap]);
    atomic<U> count{0},np{0};
    #pragma omp parallel for schedule(dynamic,32) num_threads(threads)
    for(int id=0;id<int(pars.size());id++){
        Graph<11> g(pars[id]);
        int b=g.b3();
        // Largest vertex degree is at least (b+t)/4; hence b <= 3*110/4.
        if(b>82)continue;
        int edge[11][11]={};
        for(int i=0;i<11;++i) for(int j=0;j<11;++j) if(i!=j)
           for(int k=0;k<11;k++)if(k!=i&&k!=j)edge[i][j]+=g.tri(i,j,k);
        int rows[1024],m=0;
        for(int r=0;r<2048;r+=2){
            int adj[11],t=0,mx=0;
            for(int i=0;i<11;i++){
                adj[i]=g.a[i]^r^((r>>i&1)?2047:0);
                t+=pc(adj[i]);mx=max(mx,g.d[i]+pc(adj[i]));
            }
            t/=2;
            if(t<mx||t+b>110)continue;
            if(t==mx){
                U root=0;
                for(int a:adj)root+=U(1)<<(4*pc(a));
                bool take=true;
                for(int i=0;i<11;i++)if(g.d[i]+pc(adj[i])==t){
                    U val=U(1)<<(4*pc(adj[i]));
                    for(int j=0;j<11;j++)if(j!=i)
                        val+=U(1)<<(4*(edge[i][j]+(adj[i]>>j&1)));
                    if(val>root){take=false;break;}
                }
                if(!take)continue;
            }
            rows[m++]=r;
        }
        if(!m)continue;
        Paths<11> p;p.compute(g);
        Entry temp[1024];
        for(int i=0;i<m;i++){
            V v=p.ncv(rows[i]);
            U u=pars[id]|(U(rows[i]>>1)<<45);
            if(id%20011==0)assert(direct<12>(u)==v);
            temp[i]={fingerprint(v),u};
        }
        sort(temp,temp+m);
        int used=0;
        for(int i=0;i<m;i++){
            bool skip=false;
            for(int j=used-1;j>=0&&temp[j].bin==temp[i].bin;j--)
                if(Graph<12>(temp[j].g).iso(Graph<12>(temp[i].g))){skip=true;break;}
            if(!skip)temp[used++]=temp[i];
        }
        U first=count.fetch_add(used);assert(first+used<=cap);
        copy(temp,temp+used,all.get()+first);
        if(++np%75000==0){
            #pragma omp critical
            {cerr<<"parents "<<np<<" candidates "<<count<<" time "<<sec()<<endl;}
        }
    }
    U n=count.load();
    cerr<<"Sorting "<<n<<" at "<<sec()<<endl;
    sort(all.get(),all.get()+n);
    map<V,vector<U>> expected;
    ifstream file("collisions_12_0_110.txt");
    int a;string word;
    while(file>>a>>word){
        assert(word=="NCV"&&a>=2);
        V v;
        for(int& x:v)file>>x;
        file>>word;assert(word=="classes"&&!expected.count(v));
        vector<U> &gs=expected[v];gs.resize(a);
        for(U& x:gs)file>>x;
        assert(file);
    }
    auto loaded=expected.size();
    assert(loaded>0);
    map<int,I> hist,tris;
    auto add=[&](int b,int m){assert(b<=110);hist[m]+=(b==110?1:2);tris[b]+=m;};
    for(U i=0;i<n;){
        U j=i+1;
        while(j<n&&all[j].bin==all[i].bin)j++;
        if(j==i+1)add(Graph<12>(all[i].g).b3(),1);
        else{
            vector<U> reps;
            for(U l=i;l<j;l++){
                U g=all[l].g;bool repeat=false;
                for(U h:reps)if(Graph<12>(h).iso(Graph<12>(g))){repeat=true;break;}
                if(!repeat)reps.push_back(g);
            }
            if(reps.size()==1)add(Graph<12>(reps[0]).b3(),1);
            else{
                map<V,vector<U>> exact;
                for(U g:reps)exact[direct<12>(g)].push_back(g);
                for(auto &e:exact){
                    auto &v=e.first;
                    auto &gs=e.second;
                    add(v[0],int(gs.size()));
                    if(gs.size()>1){
                        auto it=expected.find(v);assert(it!=expected.end());
                        auto &others=it->second;
                        for(U g:gs){
                            auto match=find_if(others.begin(),others.end(),
                                [g](U h){return Graph<12>(g).iso(Graph<12>(h));});
                            assert(match!=others.end());
                            others.erase(match);
                        }
                        assert(others.empty());expected.erase(it);
                    }
                }
            }
        }
        i=j;
    }
    assert(expected.empty());
    I classes=0,vectors=0;
    cout<<"b3";
    for(auto [b,k]:tris)cout<<" "<<b<<":"<<k;
    cout<<"\nhistogram";
    for(auto [m,k]:hist){cout<<" "<<m<<":"<<k;classes+=m*k;vectors+=k;}
    cout<<"\nI="<<classes<<" V="<<vectors<<" M="<<hist.rbegin()->first<<endl;
    cout<<"All "<<loaded<<" stored collision fibres matched, graph by graph, up to switching isomorphism."<<endl;
    cerr<<"Time "<<sec()<<endl;
}
