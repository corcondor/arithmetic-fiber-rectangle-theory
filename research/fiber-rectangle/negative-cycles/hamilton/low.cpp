// Exact test of the low-vertex lemmas, independent of the asymptotic counts.
// C++17, assertions enabled. Additional high vertices have no low neighbours.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Bits = uint32_t;
constexpr int LIM=9;
int t,h,n,threshold,mode;
int pc(Bits x) { int a=0; while(x){x&=x-1;++a;} return a; }
Bits bit(int i) {return Bits(1)<<i;}
int pos[LIM][LIM];
Bits nbr[LIM];
struct Forest {
    int deg[LIM]={},mate[LIM]={};
    Bits mask=0;
    Forest(){iota(mate,mate+LIM,0);}
    bool add(int u,int v){
        if(deg[u]==2 || deg[v]==2 || mate[u]==v)return false;
        int a=mate[u], b=mate[v];
        mate[a]=b; mate[b]=a;
        ++deg[u]; ++deg[v];
        mask |= bit(pos[u][v]);
        return true;
    }
};
struct Observations {
    Bits locked=0,usable=0,first=0,basis[32]={};
    int count=0,rank=0;
    void get(const Forest &s) {
        Bits internal=0;
        for(int i=t;i<n;i++)if(s.deg[i]==2)internal|=bit(i);
        if(!count){locked=internal;first=s.mask;}
        locked &= internal;
        ++count;
        if(mode==0) {
            for(int i=t;i<n;i++)for(int j=i+1;j<n;j++)
                if(s.deg[i]<2&&s.deg[j]<2&&s.mate[i]!=j)
                    usable|=bit(pos[i][j]);
            Bits v=s.mask^first;
            for(int k=0;v;k++)if(v&bit(k)){
                if(!basis[k]){basis[k]=v;++rank;break;}
                v^=basis[k];
            }
        }
    }
} obs;
void covers(int i,int v,const Forest &s) {
    if(i==t){obs.get(s);return;}
    if(s.deg[i]==2){covers(i+1,i+2,s);return;}
    for(int x=v;x<n;x++)if(nbr[i]&bit(x)){
        Forest a=s;
        if(a.add(i,x))covers(i,x+1,a);
    }
}
uint64_t cases,feasible,total,alt,ind,clq,errors;
bool shape() {
    if(pc(obs.locked)!=t-1)return false;
    int count=0;
    Bits ends=0;
    for(int i=0;i<t;i++)if(nbr[i]&(bit(t)-1))return false;
    for(int v=t;v<n;v++)if(!(obs.locked&bit(v)) && nbr[v]){
        ++count;
        if(pc(nbr[v])!=1)return false;
        ends|=nbr[v];
    }
    return count==2 && pc(ends)==2;
}
void verify(){
    ++cases;
    obs=Observations();
    covers(0,1,Forest());
    if(!obs.count)return;
    ++feasible;
    total+=obs.count;
    if(mode==1){ if(obs.locked)++errors; return; }
    if(mode==2){
        if(pc(obs.locked)==t-1){++alt;if(!shape())++errors;}
        return;
    }
    int edges=0;
    Bits S=nbr[0] & ~(bit(t)-1);
    bool I=(pc(S)==t+1), C=(pc(S)==2);
    for(int i=0;i<t;i++){
        I &= nbr[i]==S;
        C &= nbr[i]==(S|((bit(t)-1)^bit(i)));
        edges+=pc(nbr[i] & ~(bit(i+1)-1));
    }
    if(I)++ind;
    if(C)++clq;
    if(obs.locked || edges-obs.rank!=t+2*int(C))++errors;
    for(int i=t;i<n;i++)for(int j=i+1;j<n;j++){
        bool hidden=(I||C)&&(S&bit(i))&&(S&bit(j));
        if(bool(obs.usable&bit(pos[i][j]))==hidden)++errors;
    }
}

struct Change {array<int,16> image; array<int,64> onEdges;};
vector<Change> perms;
void symmetries(){
    perms.clear();
    vector<int> p(t);
    iota(p.begin(),p.end(),0);
    do {
        Change z={};
        for(int m=0;m<(1<<t);m++)for(int i=0;i<t;i++)
            if(m&(1<<i))z.image[m]|=1<<p[i];
        for(int m=0;m<1<<(t*(t-1)/2);m++)for(int i=0;i<t;i++)for(int j=i+1;j<t;j++)
            if(m&(1<<pos[i][j]))z.onEdges[m]|=1<<pos[p[i]][p[j]];
        perms.push_back(z);
    }while(next_permutation(p.begin(),p.end()));
}
array<int,5> types;
void supports(int j,int start){
    if(j<h){
        for(int x=start;x<(1<<t);x++){types[j]=x;supports(j+1,x);}
        return;
    }
    vector<const Change*> stabilizer;
    for(auto &z:perms){
        array<int,5> y={};
        for(int a=0;a<h;a++)y[a]=z.image[types[a]];
        sort(y.begin(),y.begin()+h);
        if(y<types)return;
        if(y==types)stabilizer.push_back(&z);
    }
    for(int e=0;e<1<<(t*(t-1)/2);e++){
        bool ok=true;
        for(auto p:stabilizer)if(p->onEdges[e]<e){ok=false;break;}
        if(!ok)continue;
        fill(nbr,nbr+n,0u);
        for(int a=0;a<h;a++){
            nbr[t+a]=types[a];
            for(int i=0;i<t;i++)if(types[a]&(1<<i))nbr[i]|=bit(t+a);
        }
        for(int i=0;i<t;i++)for(int v=i+1;v<t;v++)if(e&bit(pos[i][v])){
            nbr[i]|=bit(v);
            nbr[v]|=bit(i);
        }
        for(int i=0;i<t;i++)if(pc(nbr[i])<threshold){ok=false;break;}
        if(ok)verify();
    }
}
void run(int lows,int high,int kind){
    t=lows;h=high;n=t+h;mode=kind;
    threshold=t+1-mode;
    cases=feasible=total=alt=ind=clq=errors=0;
    int e=0;
    for(int i=0;i<t;i++)for(int j=i+1;j<t;j++)pos[i][j]=pos[j][i]=e++;
    for(int i=0;i<t;i++)for(int j=t;j<n;j++)pos[i][j]=pos[j][i]=e++;
    assert(e<=32);
    e=0;
    for(int i=t;i<n;i++)for(int j=i+1;j<n;j++)pos[i][j]=pos[j][i]=e++;
    types.fill(0);symmetries();supports(0,0);
    cout<<t<<" "<<h<<" "<<threshold<<" "<<cases<<" "<<feasible<<" "<<total
        <<" "<<ind<<" "<<clq<<" "<<alt<<" "<<errors<<endl;
    assert(errors==0);
}
int main(){
    cout<<"low high minimum supports feasible path_forests independent clique alternating errors\n";
    for(int t0:{2,3,4})run(t0,5,0);
    for(int t0:{3,4})run(t0,5,1);
    run(4,5,2);
}
