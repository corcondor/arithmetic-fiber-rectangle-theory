#if defined(EXCESS_SEVEN)
#define EXCESS_WORDS 79
#endif
#ifndef EXCESS_WORDS
#define EXCESS_WORDS 12
#endif
// All colours of size at least two, with sum(size-1) at most five.
// An independent search through all minimal obstructions of order >= 9.
// No external graph library or graph file is needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using U=uint64_t;
int pc(int x){return __builtin_popcount(unsigned(x));}
int low(int x){return __builtin_ctz(unsigned(x));}
double elapsed(){
    static auto t=chrono::steady_clock::now();
    return chrono::duration<double>(chrono::steady_clock::now()-t).count();
}
struct Bits{
    static constexpr int words=EXCESS_WORDS;
    array<U,words> row{};
    bool operator<(const Bits& b)const{return row<b.row;}
    bool operator==(const Bits& b)const{return row==b.row;}
    void set(int i){assert(i>=0&&i<words*64);row[i>>6]|=U(1)<<(i&63);}
    bool any()const{for(U a:row)if(a)return true;return false;}
    int size()const{int k=0;for(U a:row)k+=__builtin_popcountll(a);return k;}
    Bits operator&(const Bits& b)const{
        Bits c;
        for(int i=0;i<words;i++)c.row[i]=row[i]&b.row[i];
        return c;
    }
    Bits operator|(const Bits& b)const{
        Bits c;
        for(int i=0;i<words;i++)c.row[i]=row[i]|b.row[i];
        return c;
    }
    template<class F>void each(F f)const{
        for(int i=0;i<words;i++)
            for(U a=row[i];a;a&=a-1)f(i*64+__builtin_ctzll(a));
    }
};
using Perm=array<int,10>;
using Tower=array<Bits,5>;  // entry 0 is for the whole coloured core
struct Matrix{
    int pat=0;
    Bits exact,loose;
};
struct Block{
    int i=0,j=0;
    vector<pair<int,int>> pos;
    vector<vector<int>> relabel;
    int full()const{return (1<<pos.size())-1;}
    int permute(int a,int p)const{
        int z=0;for(int b=a;b;b&=b-1)z|=1<<relabel[p][low(b)];
        return z;
    }
    vector<Matrix> all;
    map<Bits,vector<int>> cache;
    // One representative in each orbit under the remaining permutations and block complementation.
    const vector<int>& options(Bits g){
        auto [it,fresh]=cache.try_emplace(g);
        if(!fresh)return it->second;
        vector<int>& v=it->second;
        vector<char> seen(all.size());
        for(int a=0;a<int(all.size());a++){
            if(seen[a])continue;
            v.push_back(a);
            g.each([&](int p){int b=permute(a,p);seen[min(b,full()^b)]=1;});
        }
        return v;
    }
};
struct Anchor{
    int x,y;  // negative neighbours in the two cores
    Tower match{};
};
using Test=vector<int>;
struct Search{
    int k=0,r=0,e=0;
    vector<int> sizes,first,cls,cell;
    vector<Perm> perm;
    Bits G;
    vector<Block> blocks;
    vector<int> pick;   // indices in Block.all
    vector<Anchor> anchors;
    vector<int> fixed;
    map<Tower,vector<Test>> cache;
    long long cores=0,coarseCount=0,templates=0;
    long long num[7]={},signways[7]={},tries[7]={},hard[7]={},suspicious[7]={};
    string label;
    explicit Search(vector<int> cells):sizes(cells){
        r=int(sizes.size());
        for(int i=0;i<r;i++){
            label+=to_string(sizes[i]);first.push_back(k);
            int w=0;
            for(int j=0;j<sizes[i];j++){cls.push_back(i);w|=1<<k;k++;}
            cell.push_back(w);
        }
        e=k-r;assert(k<=9&&r<=4&&(e<=5||label=="7"));
        Perm p{};iota(p.begin(),p.end(),0);
        auto gen=[&](auto &self,int i)->void{
            if(i==r){G.set(int(perm.size()));perm.push_back(p);return;}
            int a=first[i],b=a+sizes[i];
            do{self(self,i+1);}while(next_permutation(p.begin()+a,p.begin()+b));
        };
        gen(gen,0);
        for(int a=0;a<r;a++)add(a,a);
        for(int a=0;a<r;a++)for(int b=a+1;b<r;b++)add(a,b);
        pick.resize(blocks.size());
        // Allow complementing a singleton's incidences separately in each cell,
        // keeping all the induced equality constraints. Restore the signs later.
        int piv=0;for(int i:first)piv|=1<<i;
        for(int x=1;x<(1<<k);x++)if((x&piv)==0){
            map<int,Anchor> aux;
            G.each([&](int p){
                int y=0;for(int a=x;a;a&=a-1)y|=1<<perm[p][low(a)];
                aux[y].x=x;aux[y].y=y;
            });
            for(auto &[y,a]:aux){
                G.each([&](int p){
                    int im=0;for(int b=x;b;b&=b-1)im|=1<<perm[p][low(b)];
                    if(im==y)a.match[0].set(p);
                    for(int i=0;i<r;i++)if(!((im^y)&~cell[i]))a.match[i+1].set(p);
                });
                if(x==y)fixed.push_back(int(anchors.size()));
                anchors.push_back(a);
            }
        }
        assert(int(fixed.size())==(1<<e)-1);
    }
    void add(int a,int b){
        Block B;B.i=a;B.j=b;
        int index[10][10]={};
        for(int x=0;x<k;x++)for(int y=x+1;y<k;y++)
            if(cls[x]==a&&cls[y]==b){
                index[x][y]=index[y][x]=int(B.pos.size());
                B.pos.emplace_back(x,y);
            }
        assert(!B.pos.empty());
        for(auto &p:perm){
            vector<int> w;
            for(auto [x,y]:B.pos)w.push_back(index[p[x]][p[y]]);
            B.relabel.push_back(w);
        }
        if(label=="7"){blocks.push_back(move(B));return;}
        int am=(B.full()+1)/2;
        B.all.resize(am);
        for(int a=0;a<am;a++){
            auto &w=B.all[a];w.pat=a;
            G.each([&](int p){
                int u=B.permute(a,p);
                if(u==a)w.exact.set(p);
                if(u==a||u==(a^B.full()))w.loose.set(p);
            });
        }
        blocks.push_back(move(B));
    }
    Tower allowed(const Tower& H,int j)const{
        Tower ans{};
        for(int i=0;i<=r;i++)ans[i]=H[i]&anchors[j].match[i];
        return ans;
    }
    bool proper(const Tower& T)const{
        for(int i=1;i<=r;i++)if(!T[i].any())return false;
        return true;
    }
    const vector<Test>& candidate(const Tower& H){
        auto [where,inserted]=cache.try_emplace(H);
        auto &out=where->second;
        if(!inserted)return out;
        // h-1 singleton masks can be aligned by a common core automorphism.
        // They are pairwise distinct up to complement in each cell.
        for(int v=0;v<int(anchors.size());v++){
            if(anchors[v].x==anchors[v].y)continue;
            Tower init=allowed(H,v);
            if(!proper(init)||(label=="7"&&!init[0].any()))continue;
            Test list{v};
            auto expand=[&](auto &self,const Tower& T,Bits full,int index)->void{
                int h=int(list.size());
                if(!T[0].any()){
                    if(k+h<=8)return;
                    // Deleting any one earlier singleton must leave a solution.
                    for(int i=1;i<h;i++){
                        Bits w=init[0];
                        for(int j=1;j<h;j++)if(i!=j)w=w&anchors[list[j]].match[0];
                        if(!w.any())return;
                    }
                    out.push_back(list);return;
                }
                if(h==e)return;
                for(int j=index;j<int(fixed.size());j++){
                    int f=fixed[j];
                    // We may choose the final constraint v to have the smallest orbit stabilizer.
                    Bits q=H[0]&anchors[f].match[0];
                    if(q.size()<init[0].size() || q==H[0])continue;
                    Bits g=full&anchors[f].match[0];
                    if(!g.any())continue;  // joint alignment of rows independent of the core
                    auto w=allowed(T,f);
                    if(!proper(w)||w[0]==T[0])continue;
                    list.push_back(f);self(self,w,g,j+1);list.pop_back();
                }
            };
            expand(expand,init,anchors[v].match[0],0);
        }
        templates+=out.size();
        return out;
    }

    // At k=9 there can also be a minimal counterexample without singletons.
    // Align the three pairs first. Unordered columns impose only partial
    // prescriptions on the three vertices of the first colour.
    void alternate(){
        if(k!=9)return;
        assert(label=="3222");
        for(int z=1;z<8;z++){
            Tower T;T.fill(G);
            bool same=true;
            for(int i=0;i<int(blocks.size());i++){
                const Block& b=blocks[i];
                const Matrix& a=b.all[pick[i]];
                Bits g=a.exact;
                if(!b.i&&b.j&&(z>>(b.j-1)&1)){
                    int target=0;
                    for(int t=a.pat;t;t&=t-1)target|=1<<(low(t)^1);
                    if(target==a.pat){same=true;break;} // redundant swapped column
                    same=false;g=Bits{};
                    G.each([&](int p){if(b.permute(a.pat,p)==target)g.set(p);});
                }
                T[0]=T[0]&g;
                for(int j=0;j<r;j++)if(j!=b.i&&j!=b.j)T[j+1]=T[j+1]&g;
            }
            if(!same&&!T[0].any()&&proper(T))evaluate({},z);
        }
    }
    void generate(int depth,Bits loose,const Tower& H){
        if(depth==int(blocks.size())){
            ++cores;
            if(k==9)alternate();
            for(const Test& L:candidate(H))evaluate(L,0);
            if(cores%250000==0)cerr<<label<<" at "<<cores<<" diagrams "<<cache.size()
                <<" candidates "<<accumulate(num,num+7,0LL)<<" sec "<<elapsed()<<endl;
            return;
        }
        auto &b=blocks[depth];
        for(int a:b.options(loose)){
            pick[depth]=a;
            const auto& u=b.all[a];
            auto T=H;T[0]=H[0]&u.exact;
            for(int j=0;j<r;j++)if(j!=b.i&&j!=b.j)T[j+1]=H[j+1]&u.exact;
            generate(depth+1,loose&u.loose,T);
        }
    }
    // For one block of seven points, form the stabilisers only for
    // representatives.  There are 21 edge positions and 7! permutations.
    void seven(){
        assert(label=="7" && k==7 && r==1 && G.size()==5040);
        auto &b=blocks[0];assert(b.full()==(1<<21)-1);
        vector<unsigned char> seen(1<<21);
        for(int a=0;a<=b.full();a++)if(!seen[a]){
            Tower H;H.fill(G);H[0]=Bits{};
            G.each([&](int p){
                int y=b.permute(a,p);
                seen[y]=seen[y^b.full()]=1;
                if(y==a)H[0].set(p);
            });
            ++cores;
            if(H[0].size()==1 || H[0].size()==5040)continue;
            pick[0]=a;
            for(const Test& L:candidate(H))evaluate(L,0);
            if(cores%50==0)cerr<<label<<" at "<<cores<<" diagrams "<<cache.size()
                <<" candidates "<<accumulate(num,num+7,0LL)<<" sec "<<elapsed()<<endl;
        }
        assert(cores==522);
    }
    void run(){
        Tower full;full.fill(G);
        if(label=="7")seven();else generate(0,G,full);
        cout<<label<<" order "<<k<<" permutations "<<perm.size()<<" core-orbits "<<cores
            <<" subgroup-lists "<<cache.size()<<" anchor-tests "<<templates<<endl;
        for(int h=0;h<=e;h++)if(num[h])
            cout<<label<<" singletons "<<h<<" configurations "<<num[h]<<" signed-tests "
                <<signways[h]<<" direct "<<tries[h]<<" forests "<<hard[h]<<" unresolved "<<suspicious[h]<<endl;
        cerr<<label<<" sec "<<elapsed()<<endl;
    }
    struct Weighted{
        int adj[16]{};
        int mark[16][16]{};
        void edge(int i,int j,int id){
            assert(i!=j&&!(adj[i]>>j&1));
            adj[i]|=1<<j;adj[j]|=1<<i;
            mark[i][j]=mark[j][i]=id;
        }
    };
    static U scramble(U x){
        x+=0x9e3779b97f4a7c15ULL;
        x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x=(x^(x>>27))*0x94d049bb133111ebULL;
        return x^(x>>31);
    }
    // One endpoint weight per colour and a weight per vertex.
    // Summing by parity mask lets us test all block signs at once.
    void path_sums(const Weighted& W,int n,int single,U sign,vector<U>& z)const{
        U X[16]{};
        for(int i=0;i<n;i++)X[i]=scramble(772+(i<k?cls[i]:r+i-k));
        U base=scramble(97)|1;
        auto add=[&](auto &self,int v,int used,int parity,U factor)->void{
            z[parity]+=X[v]*factor;
            for(int bits=W.adj[v]&~used;bits;bits&=bits-1){
                int w=low(bits);
                self(self,w,used|(1<<w),parity^W.mark[v][w],factor*base);
            }
        };
        for(int i=0;i<n;i++){
            // When there is a distinguished singleton, its row alone
            // of the path matrix already discards many pairs.
            if(single>=0&&i!=single)continue;
            add(add,i,1<<i,0,X[i]*sign);
        }
    }
    // Direct enumeration of simple paths, followed by a subset recurrence
    // for unordered collections. All arithmetic is in Z/(2^64).
    U evaluation(const Weighted& W,int n,int neg,int seed)const{
        U H[16][2]{},T[16][16]{};
        for(int i=0;i<n;i++)for(int b=0;b<2;b++)
            H[i][b]=scramble(seed+113*(i<k?cls[i]:r+i-k)+b);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            T[i][j]=H[i][0]*H[j][0]+H[i][1]*H[j][1];
        U base=scramble(seed+31)|1;
        vector<U> P(1<<n),F(1<<n);
        for(int i=0;i<n;i++){
            auto add=[&](auto &self,int v,int used,U prod)->void{
                P[used]+=prod*T[i][v];
                for(int bits=W.adj[v]&~used;bits;bits&=bits-1){
                    int w=low(bits);U mul=(neg&W.mark[v][w])?-base:base;
                    self(self,w,used|(1<<w),prod*mul);
                }
            };
            add(add,i,1<<i,base);
        }
        F[0]=1;
        for(int S=1;S<(1<<n);S++){
            int a=S&(S-1),b=S^a;
            U f=F[a];
            for(int d=a;;d=(d-1)&a){
                f+=F[a^d]*P[d|b];
                if(!d)break;
            }
            F[S]=f;
        }
        return F.back();
    }
    void evaluate(const Test &L,int swapcode){
        int h=int(L.size()),n=k+h;
        assert(n<16);
        ++num[h];
        Weighted A,B;
        int rep[16];iota(rep,rep+16,0);
        int dim=0;
        auto add_block=[&](int i,int j){
            int x=rep[i],y=rep[j];if(x==y)return 1<<dim++;
            for(int&v:rep)if(v==y)v=x;
            return 0;
        };
        for(int i=0;i<int(blocks.size());i++)if(pick[i]){
            const auto &b=blocks[i];
            int tag=add_block(b.i,b.j),u=pick[i];
            // Subtract the majority sign independently in each block.
            if(2*pc(u)>int(b.pos.size()))u^=b.full();
            for(int t=u;t;t&=t-1){
                auto [x,y]=b.pos[low(t)];
                A.edge(x,y,tag);
                if(swapcode&&!b.i&&b.j&&(swapcode>>(b.j-1)&1))
                    y=first[b.j]+(1-(y-first[b.j]));
                B.edge(x,y,tag);
            }
        }
        for(int j=0;j<h;j++){
            const auto &w=anchors[L[j]];
            for(int i=0;i<r;i++)if(cell[i]&w.x){
                int neg=add_block(i,r+j);
                int x=w.x&cell[i],y=w.y&cell[i];
                assert(pc(x)==pc(y));
                if(2*pc(x)>sizes[i]){x^=cell[i];y^=cell[i];}
                for(int b=x;b;b&=b-1)A.edge(low(b),k+j,neg);
                for(int b=y;b;b&=b-1)B.edge(low(b),k+j,neg);
            }
        }
        int count=1<<dim;
        signways[h]+=count;
        vector<U> z(count);
        int v=h?k:-1;
        path_sums(A,n,v,1,z);path_sums(B,n,v,U(-1),z);
        auto convert=[&](){
            for(int b=1;b<count;b<<=1)for(int k=0;k<count;k+=b+b)
                for(int j=k;j<k+b;j++){
                    U a=z[j],c=z[j+b];z[j]=a+c;z[j+b]=a-c;
                }
        };
        convert();
        if(find(z.begin(),z.end(),U(0))==z.end())return;
        vector<U> first_values=z;
        if(h){
            fill(z.begin(),z.end(),0);
            path_sums(A,n,-1,1,z);path_sums(B,n,-1,U(-1),z);
            convert();
        }
        for(int p=0;p<count;p++)if(!first_values[p]){
            ++tries[h];
            if(z[p])continue;
            ++hard[h];
            if(evaluation(A,n,p,7717)!=evaluation(B,n,p,7717))continue;
            if(evaluation(A,n,p,6267)!=evaluation(B,n,p,6267))continue;
            ++suspicious[h];
            {
                cout<<label<<" pending ";
                for(int a:pick)cout<<a<<",";
                cout<<" swaps "<<swapcode<<" signs "<<p<<" anchor";
                for(int j:L)cout<<" "<<anchors[j].x<<":"<<anchors[j].y;
                cout<<endl;
            }
        }
    }

};
int main(int argc,char**argv){
    elapsed();
    #ifdef EXCESS_SEVEN
    for(auto s:{"7"}){
#else
    for(auto s:{"5","6","42","33","322","52","43","422","332","3222"}){
#endif
        if(argc>1&&find(argv+1,argv+argc,string(s))==argv+argc)continue;
        vector<int> sizes;
        int count=1;
        for(auto c:string(s)){sizes.push_back(c-'0');for(int j=2;j<=c-'0';j++)count*=j;}
        if(count>EXCESS_WORDS*64)continue;
        Search a(sizes);a.run();
    }
}
