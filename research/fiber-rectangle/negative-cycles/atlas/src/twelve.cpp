// Exact enumeration of multiplicities for K_12.
// Run parents.cpp first. C++17. Use -fopenmp optionally. No data from OEIS needed.
// Invocation: twelve [threads=3 [b3min=0 [b3max=110 [parent_limit=0]]]]
#include "paths.hpp"
#include <atomic>
#include <memory>
#ifdef _OPENMP
#include <omp.h>
#endif
using V=array<int,10>;
using T=uint32_t;
inline U mix(U x){
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}
// 31 bits for the pair (parent number, extension), 33 bits for the bucket.
// Equal vectors have to be in the same bucket. No reliance on random equality.
const U MASK=(U(1)<<31)-1;
struct Candidate{U hash;int y;};
int main(int argc,char**argv){
    int threads=argc>1?atoi(argv[1]):3;
    int L=argc>2?atoi(argv[2]):0,H=argc>3?atoi(argv[3]):110;
    int limit=argc>4?atoi(argv[4]):0;
    assert(0<=L&&L<=H&&H<=110);
    vector<U> pars(1182004);
    ifstream f("s11.bin",ios::binary);
    f.read((char*)pars.data(),pars.size()*sizeof(U));assert(f.gcount()==I(pars.size()*sizeof(U)));
    if(limit>0&&limit<int(pars.size()))pars.resize(limit);
    int count=pars.size();
    auto graph=[&](U id)->U{return pars[(id&MASK)>>10]|((id&1023)<<45);};
    sec();
    U capacity=limit>0?min(U(54000000),U(256)*count+1000000):(L==H?15000000u:54000000u);
    unique_ptr<U[]> keys(new U[capacity]);
    atomic<U> used{0},calls{0},processed{0};
    #pragma omp parallel for schedule(dynamic,64) num_threads(threads)
    for(int idx=0;idx<count;idx++){
        Graph<11> g(pars[idx]);
        int b=g.b3();
        if(b>H||4*b<3*L)continue;
        int Y[1024],m=0;
        int tc[11][11];
        for(int i=0;i<11;++i)for(int j=0;j<11;++j){
            int x=pc(g.a[i]^g.a[j]);
            tc[i][j]=g.s(i,j)<0?11-x:x;
        }
        for(int r=0;r<2048;r+=2){
            int d[11],ds=0,mn=66;
            for(int i=0;i<11;i++){
                int p=pc(g.a[i]^r);if(r>>i&1)p=11-p;
                ds+=p;d[i]=p;mn=min(mn,p+g.d[i]);
            }
            int t=ds>>1;
            if(t>mn||b+t<L||b+t>H)continue;
            if(t==mn){
                // Tie break using the sum of squares of incident negative triangle counts on edges.
                int self=0;for(int x:d)self+=x*x;
                bool ok=true;
                for(int i=0;i<11&&ok;i++)if(d[i]+g.d[i]==t){
                    int z=d[i]*d[i];
                    for(int j=0;j<11;j++)if(i!=j){
                        int w=tc[i][j]+(((g.a[i]>>j)^(r>>i)^(r>>j))&1);z+=w*w;
                    }
                    if(z<self)ok=false;
                    if(z==self){
                        // A further invariant for tied roots, preserving at least one root.
                        // Include the common edge in BOTH full modular sums: comparing
                        // residues after dropping it would not define a common order.
                        U a=mix(100*d[i]+t),c=a;
                        for(int j=0;j<11;j++)if(i!=j){
                            int w=tc[i][j]+(((g.a[i]>>j)^(r>>i)^(r>>j))&1);
                            a+=mix(100*d[j]+d[j]+g.d[j]);
                            c+=mix(100*w+d[j]+g.d[j]);
                        }
                        if(c<a)ok=false;
                    }
                }
                if(!ok)continue;
            }
            Y[m++]=r;
        }
        if(!m)continue;
        Paths<11> paths;paths.compute(g);
        U constpart=0,coef[11][11]={};
        for(int k=3;k<=12;k++){
            U z=mix(k+41);
            constpart+=z*U(paths.C[k]);
            for(int i=0;i<11;i++)for(int j=i+1;j<11;j++)coef[i][j]+=z*U(paths.P[k][i][j]);
        }
        // Quadratic polynomial on the extension signs.
        Candidate a[1024];
        for(int l=0;l<m;l++){
            int r=Y[l];U sum=constpart;
            for(int i=0;i<11;i++)for(int j=i+1;j<11;j++){
                U x=coef[i][j];sum+=((r>>i)^(r>>j))&1?-x:x;
            }
            a[l]={mix(sum)&~MASK,r>>1};
        }
        sort(a,a+m,[](Candidate x,Candidate y){return x.hash<y.hash;});
        int n=0;
        U key[1024];
        for(int i=0;i<m;i++){
            U id=a[i].hash|(U(idx)<<10)|U(a[i].y);
            bool dup=false;
            for(int j=n-1;j>=0&&(key[j]&~MASK)==a[i].hash;j--)
                if(Graph<12>(graph(id)).iso(Graph<12>(graph(key[j])))){dup=true;break;}
            if(!dup)key[n++]=id;
        }
        auto off=used.fetch_add(n);
        if(off+n>capacity){cerr<<"storage limit; split into b3 intervals\n";abort();}
        copy(key,key+n,keys.get()+off);
        auto done=calls.fetch_add(1)+1;
        if(done%50000==0){
            #pragma omp critical
            {cerr<<"parent paths "<<done<<" emitted "<<used.load()<<" elapsed "<<sec()<<"s\n";}
        }
    }
    auto total=used.load();
    cerr<<"path calls "<<calls<<" emitted "<<total<<" elapsed "<<sec()<<"s\n";
    sort(keys.get(),keys.get()+total);
    cerr<<"sorted at "<<sec()<<"s\n";
    map<int,I> freq;
    map<int,I> perTriangle;
    ofstream file("collisions_12_"+to_string(L)+"_"+to_string(H)+(limit?"_sample":"")+".txt");
    I matched=0,dupcount=0;
    auto add=[&](int b,int num){int w=b==110?1:2;freq[num]+=w;perTriangle[b]+=num;};
    int best=0;
    for(U i=0,report=5000000;i<total;){
        if(i>=report){cerr<<"resolved "<<i<<" elapsed "<<sec()<<"s\n";report+=5000000;}
        U j=i+1;
        while(j<total&&!((keys[i]^keys[j])&~MASK))j++;
        if(i+1==j){
            auto gg=Graph<12>(graph(keys[i]));
            add(gg.b3(),1);
        }else{
            if(j==i+2&&Graph<12>(graph(keys[i])).iso(Graph<12>(graph(keys[i+1])))){
                dupcount++;add(Graph<12>(graph(keys[i])).b3(),1);
                i=j;continue;
            }
            map<V,vector<U>> sub;
            for(U k=i;k<j;k++){
                U u=graph(keys[k]);auto v=direct<12>(u);matched++;
                assert(v[0]>=L&&v[0]<=H);
                auto &vec=sub[v];bool dup=false;
                for(U z:vec)if(Graph<12>(u).iso(Graph<12>(z))){dup=true;break;}
                if(!dup)vec.push_back(u);else dupcount++;
            }
            for(auto &item:sub){
                int n=item.second.size();add(item.first[0],n);
                if(n>1){
                    file<<n<<" NCV";print_vec(item.first,file);file<<" classes";print_vec(item.second,file);file<<"\n";
                    if(n>best){
                        best=n;
                        cerr<<"best "<<n<<" NCV";print_vec(item.first,cerr);cerr<<" classes";print_vec(item.second,cerr);cerr<<endl;
                    }
                }
            }
        }
        i=j;
    }
    I vectors=0,classes=0;
    cout<<"b3";
    for(auto [k,y]:perTriangle)cout<<" "<<k<<":"<<y;
    cout<<"\nhistogram";
    for(auto [n,c]:freq){cout<<" "<<n<<":"<<c;classes+=n*c;vectors+=c;}
    cout<<"\nI="<<classes<<" V="<<vectors<<" M="<<best<<" recomputed="<<matched<<" duplicates="<<dupcount<<endl;
    if(!limit&&L==0&&H==110)assert(classes==87723296);
    cerr<<"total time "<<sec()<<"s\n";
}
