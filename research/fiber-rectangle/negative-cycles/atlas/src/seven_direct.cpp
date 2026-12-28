// One 7-vertex cell and any number of singleton cells.
// Direct integer test using ordinary paths in a 0-1 graph. Independent of
// excess.cpp: use small sides of cuts, unweighted paths and local transporters.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Perm=array<int,7>;
using Table=array<unsigned char,128>;
using Mask=bitset<720>;
int pc(int s){return __builtin_popcount(unsigned(s));}
int low(int s){return __builtin_ctz(unsigned(s));}
int edge(int i,int j){if(i<j)swap(i,j);return (i*(i-1))/2+j;}
struct Map {
    Table image{};
    array<int,21> images{};
    explicit Map(Perm p) {
        for(int x=1;x<128;x++) image[x]=image[x&(x-1)]|(1<<p[low(x)]);
        for(int i=1;i<7;i++)for(int j=0;j<i;j++)images[edge(i,j)]=1<<edge(p[i],p[j]);
    }
    int act(int g)const{
        int r=0;
        for(;g;g&=g-1)r|=images[low(g)];
        return r;
    }
};
struct Plain {
    array<int,13> nei{};
    void join(int i,int j){nei[i]|=1<<j;nei[j]|=1<<i;}
    Plain(int g,int first,const vector<int>& fixed){
        if(pc(g)>10)g^=(1<<21)-1;
        for(int i=1;i<7;i++)for(int j=0;j<i;j++)if((g>>edge(i,j))&1)join(i,j);
        int a=7;
        for(int x=first;x;x&=x-1)join(a,low(x));
        for(int z:fixed){++a;for(int x=z;x;x&=x-1)join(a,low(x));}
    }
    // Source a is a singleton. Column 0 for a core endpoint, 1..6 for leaves.
    using Counts=array<array<int64_t,7>,14>;
    Counts row(int a)const{
        Counts c{};
        auto walk=[&](auto& self,int j,int used)->void{
            ++c[pc(used)][j<7?0:j-6];
            for(int x=nei[j]&~used;x;x&=x-1) self(self,low(x),used|(x&-x));
        };
        walk(walk,a,1<<a);
        return c;
    }
};
struct Check {
    vector<int> sides;
    long long graphs=0,all[7]{},first[7]{},other[7]{},residual[7]{};
    int g=0;
    Check(){for(int x=1;x<128;x++)if(pc(x)<=3)sides.push_back(x);}
    void test(int x,int y,const vector<int>& on){
        int h=int(on.size())+1;
        assert(h>=2&&h<=6);
        ++all[h];
        Plain a(g,x,on),b(g,y,on);
        if(a.row(7)!=b.row(7)){++first[h];return;}
        for(int j=8;j<7+h;j++)if(a.row(j)!=b.row(j)){++other[h];return;}
        ++residual[h];
        if(residual[h]<=4){
            cout<<"unresolved "<<g<<" "<<x<<" "<<y;
            for(int z:on)cout<<" "<<z;
            cout<<endl;
        }
    }
    void pairtest(int x,int y,const vector<const Map*>& trans,const int *stabilizer){
        const int a=int(trans.size());
        assert(a>0&&a<=720);
        vector<int> cand;
        array<Mask,128> fixes{};
        Mask start;
        for(int i=0;i<a;i++)start.set(i);
        for(int z:sides) {
            if(stabilizer[z]<a || pc(z&x)!=pc(z&y))continue;
            for(int i=0;i<a;i++)if(trans[i]->image[z]==z)fixes[z].set(i);
            if(fixes[z]!=start)cand.push_back(z);
        }
        vector<int> on;
        // Split the ground set by the common cuts. Row histograms agree iff
        // every part meets x and y equally. All earlier cuts are fixed.
        array<int,7> P{};P[0]=127;
        auto dfs=[&](auto& self,int pos,const Mask& allowed,array<int,7> cells,int nc)->void{
            for(int j=pos;j<int(cand.size());j++){
                int z=cand[j]; Mask next=allowed&fixes[z];
                if(next==allowed)continue;
                auto split=cells;int ns=nc;bool ok=true;
                for(int h=0;h<nc;h++){
                    int b=cells[h]&z;
                    if(!b||b==cells[h])continue;
                    if(pc(b&x)!=pc(b&y)){ok=false;break;}
                    split[ns++]=b;split[h]^=b;
                }
                if(!ok)continue;
                on.push_back(z);
                if(next.none()){
                    for(int remove:on){
                        Mask witness=start;
                        for(int u:on)if(remove!=u)witness&=fixes[u];
                        if(witness.none()){ok=false;break;}
                    }
                    if(ok)test(x,y,on);
                } else if(on.size()<5) self(self,j+1,next,split,ns);
                on.pop_back();
            }
        };
        dfs(dfs,0,start,P,1);
    }
    void graph(const vector<const Map*>& aut){
        if(aut.size()==1||aut.size()==5040)return;
        int stab[128]={};
        for(int x:sides)for(auto p:aut)stab[x]+=(p->image[x]==x);
        for(int x:sides)if(stab[x]<int(aut.size())){
            array<vector<const Map*>,128> movers;
            for(auto p:aut)if(p->image[x]!=x)movers[p->image[x]].push_back(p);
            for(int y:sides)if(!movers[y].empty()){
                assert(int(movers[y].size())==stab[x]);
                pairtest(x,y,movers[y],stab);
            }
        }
    }
    int run(){
        vector<Map> maps;
        Perm pi={0,1,2,3,4,5,6};
        do{maps.emplace_back(pi);}while(next_permutation(pi.begin(),pi.end()));
        vector<unsigned char> seen(1<<21);
        // 21 is odd. Exactly one graph in a complementary pair has <=10 edges.
        for(g=0;g<(1<<21);g++)if(pc(g)<=10&&!seen[g]){
            vector<const Map*> aut;
            for(const auto& p:maps){
                int u=p.act(g);
                seen[u]=1;
                if(u==g)aut.push_back(&p);
            }
            ++graphs;
            graph(aut);
        }
        cout<<"graphs "<<graphs<<" sides "<<sides.size()<<"\n";
        for(int i=2;i<=6;i++)cout<<"singles "<<i<<" tested "<<all[i]<<" first "<<first[i]
            <<" later "<<other[i]<<" unresolved "<<residual[i]<<"\n";
        if(graphs!=522 || all[2]!=293492 || all[3]!=6976)return 1;
        for(int i=2;i<=6;i++)if(residual[i]||(i>3&&all[i]))return 2;
        return 0;
    }
};
int main(){return Check().run();}
