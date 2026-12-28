// Standalone exact computation for ordinary graphs on <= 8 vertices.
// Build with g++ -O3 -std=c++17 check_short.cpp -o check_short
// Do not define NDEBUG. No list of graphs or isomorphism library is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using U=uint32_t;
using A=array<int,8>;
constexpr int pc(unsigned v){return __builtin_popcount(v);}
constexpr int lo(unsigned v){return __builtin_ctz(v);}
int ix(int i,int j){return i*(i-1)/2+j;} // i>j
A graph(int n,U x){
    A a{};
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(x>>ix(i,j)&1) {
        a[i]|=1<<j;a[j]|=1<<i;
    }
    return a;
}
// Only permutations respecting a vertex invariant are needed to canonicalize.
// Among the vertices with tied invariants, use every possible order.
U canonical(int n,const A& a){
    A p{},key{};
    iota(p.begin(),p.end(),0);
    for(int i=0;i<n;i++){
        key[i]=64*pc(a[i]);
        for(int t=a[i];t;t&=t-1)key[i]+=pc(a[lo(t)]);
    }
    sort(p.begin(),p.begin()+n,[&](int u,int v){
        return key[u]!=key[v]?key[u]<key[v]:u<v;
    });
    // Old and new labels give the same set of candidate encodings.
    U best=~0u;
    auto search=[&](auto &&f,int i)->void{
        if(i==n){
            U bits=0;
            for(int j=1;j<n;j++)for(int k=0;k<j;k++)
                bits|=U((a[p[j]]>>p[k])&1)<<ix(j,k);
            best=min(best,bits);return;
        }
        int j=i+1;
        while(j<n&&key[p[i]]==key[p[j]])j++;
        do{f(f,j);}while(next_permutation(p.begin()+i,p.begin()+j));
    };
    search(search,0);
    return best;
}
// Every graph can be formed by adjoining a minimum-degree vertex.
// After deleting it, at least one labeling of the remaining graph is in g.
set<U> extend(int n,const set<U>& g){
    set<U> h;
    for(U x:g)for(int m=0;m<(1<<(n-1));m++){
        U y=x|(U(m)<<ix(n-1,0));
        A a=graph(n,y);
        bool keep=true;
        for(int i=0;i<n-1;i++)if(pc(a[i])<pc(m))keep=false;
        if(keep)h.insert(canonical(n,a));
    }
    return h;
}
using PF=array<int,32>;
using Cyc=array<int,9>;
using Key=pair<PF,Cyc>;
Key profile(int n,U x){
    A a=graph(n,x);
    int path[256]={},forest[256][5]={};
    PF P{};Cyc Z{};
    // Grow ordered paths one vertex at a time. A cycle is closed only at
    // its least vertex. Both orientations are still counted at this stage.
    auto go=[&](auto&& f,int s,int t,int mask)->void{
        if(s!=t){
            path[mask]++;
            if(pc(mask)>=3&&s==lo(mask)&&(a[t]>>s&1))Z[pc(mask)]++;
        }
        for(int b=a[t]&~mask;b;b&=b-1)f(f,s,lo(b),mask|(b&-b));
    };
    for(int s=0;s<n;s++)go(go,s,s,1<<s);
    for(int &r:Z){assert(r%2==0);r/=2;}
    for(int &r:path){assert(r%2==0);r/=2;}
    // Separate the path containing the least covered vertex. A forest with
    // p nontrivial paths and k edges has exactly k+p covered vertices.
    forest[0][0]=1;
    for(int s=1;s<1<<n;s++){
        int t=s&(s-1);
        for(int u=t;u;u=(u-1)&t){
            int v=(s&-s)|u;
            for(int p=1;p<=pc(s)/2;p++)
                forest[s][p]+=path[v]*forest[s^v][p-1];
        }
        for(int p=1;p<=pc(s)/2;p++)P[(pc(s)-p)*4+p-1]+=forest[s][p];
    }
    return {P,Z};
}
bool prime_graph(int n,U x){
    A a=graph(n,x);
    for(int s=1;s<(1<<n)-1;s++)if(pc(s)>1){
        bool module=true;
        for(int i=0;i<n;i++)if(!(s>>i&1)&&(a[i]&s)&&(a[i]&s)!=s)module=false;
        if(module)return false;
    }
    return true;
}
void describe(int n,U x){
    cout<<"graph "<<x<<" edges";
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)
        if(x>>ix(j,i)&1)cout<<" "<<i<<j;
    cout<<"\n";
}

// Additional checks for the negative triangle histogram.
// Profiles are produced by the generator from src/count_eight.cpp, above.
struct Stats{int b,c,T,psi,D,R,triF;};
Stats totals(int n, U x, const Key& K) {
    A G=graph(n,x),t{};
    auto p=[&](int k,int h){return K.first[k*4+h-1];};
    auto neg=[&](int i,int j){return (G[i]>>j)&1;};
    int C4=0,B=0,T=0,D=0,R=0,F1=0,F2=0,F3=0;
    vector<int> h3,p2,tri,edges;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        if(neg(i,j))edges.push_back((1<<i)|(1<<j));
        for(int k=j+1;k<n;k++){
            int mask=(1<<i)|(1<<j)|(1<<k),f=neg(i,j)+neg(i,k)+neg(j,k);
            if(f==3)h3.push_back(mask);
            for(int q=0;q<f*(f-1)/2;q++)p2.push_back(mask);
            if(f%2){tri.push_back(mask);B++;t[i]++;t[j]++;t[k]++;}
        }
    }
    for(int i=0;i<n;i++){
        T+=t[i]*t[i];
        for(int j=0;j<n;j++)if(i!=j)
        for(int k=max(i,j)+1;k<n;k++)for(int l=0;l<k;l++)if(i!=l&&j!=l&&i<l){
            // k is the maximum, i and l are its two neighbours.
            C4+=(neg(i,j)+neg(j,l)+neg(l,k)+neg(k,i))%2;
        }
    }
    for(int u:h3){
        for(int v:edges)F1+=!(u&v);
        for(int v:p2)F2+=!(u&v);
        for(int v:h3)F3+=!(u&v);
    }
    for(int u:tri)for(int v:tri)R+=!(u&v);
    for(int u:p2)for(int v:p2)D+=!(u&v);
    assert((R|D|F3)%2==0);R/=2;D/=2;F3/=2;
    int m=p(1,1),Y=(n-5)*F1-2*F2+4*F3;
    assert(m==pc(x)&&int(p2.size())==p(2,1)&&int(h3.size())==K.second[3]);
    assert(B==(n-2)*m-2*p(2,1)+4*K.second[3]);
    assert(C4==(n-2)*(n-3)*m-2*(n-3)*p(2,1)-4*p(2,2)+4*p(3,1)-8*K.second[4]);
    assert(D==p(4,2)+2*p(4,3)+4*p(4,4)-(m-3)*p(3,3));
    assert(R==(n-4)*(n-5)*p(2,2)-2*(n-5)*p(3,2)+4*D+4*Y);
    assert(T==B*B+(3*n-7)*B-2*C4-2*R);
    return {B,C4,T,Y,D,R,(int)h3.size()};
}
int main(){
#ifdef NDEBUG
#error Do not disable tests
#endif
    int expected[]={1,1,2,4,11,34,156,1044,12346};
    set<U> reps{0};
    for(int n=1;n<=8;n++){
        reps=extend(n,reps);
        assert(int(reps.size())==expected[n]);
        if(n<6)continue;
        using Short=array<int,12>;
        map<Short,vector<pair<U,Stats>>> moves;
        int tf=0,nonzero=0,np=0,changes=0,overlap=0;
        for(U x:reps){
            Key k=profile(n,x);auto v=totals(n,x,k);
            tf+=!v.triF;nonzero+=v.psi!=0;
            Short s{};int i=0;
            for(int h=1;h<=4;h++)for(int p=1;p<=h;p++)s[i++]=k.first[4*h+p-1];
            s[i++]=k.second[3];s[i++]=k.second[4];
            assert(i==12);
            auto& L=moves[s];
            for(auto [y,w]:L){
                np++;
                assert(v.T-w.T==-8*(v.psi-w.psi));
                if(v.T!=w.T){
                    if(++changes==1){
                        cout<<"First P(<=4),Z3,Z4 pair with different T at n="<<n<<"\n";
                        describe(n,y);describe(n,x);
                        cout<<"T "<<w.T<<" "<<v.T<<" Psi "<<w.psi<<" "<<v.psi<<"\n";
                    }
                }
                if(!v.triF){assert(v.T==w.T);overlap++;}
            }
            L.emplace_back(x,v);
        }
        cout<<"n="<<n<<" graphs="<<reps.size()<<" triangle_free="<<tf<<" nonzero_Psi="<<nonzero
            <<" matching_short_profile_pairs="<<np<<" triangle_free_pairs="<<overlap<<" differing_T="<<changes<<endl;
    }
    cout<<"PASS\n";
}
