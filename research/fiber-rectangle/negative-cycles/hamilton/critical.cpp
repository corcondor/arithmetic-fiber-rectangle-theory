// C++17. Generate maximal graphs of maximum degree k-1 on 2k vertices.
// Their complements are edge-minimal Dirac graphs. Check all supergraphs
// through order 10, and use the upward step of critical.tex at order 12.
// No input files, randomization or external graph libraries.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <cstdlib>
#include <set>
#include <vector>
#ifdef NDEBUG
#error Assertions are required.
#endif
using namespace std;
constexpr int Max=12;
using Row=array<int,Max>;
inline int pc(int x){return __builtin_popcount(unsigned(x));}
inline int first(int x){assert(x);return __builtin_ctz(unsigned(x));}
inline int takebit(int& x){int i=first(x);x&=x-1;return i;}
int n,cap,full,deficient;
Row g{};
set<Row> found;

// Ordered equitable refinement and individualisation. At a discrete leaf
// the code is the entire adjacency matrix under this labelling.
Row canonical(Row cells,int size){
    for(int i=0;i<size;++i){
        for(int j=0;j<size;++j)if(pc(cells[j])>=2){
            int counts[Max+1]={},parts=0;
            for(int t=cells[j];t;){
                int v=takebit(t);
                int& x=counts[pc(g[v]&cells[i])];
                parts+=x==0;
                x|=1<<v;
            }
            if(parts<2)continue;
            for(int z=size-1;z>j;--z)cells[z+parts-1]=cells[z];
            for(int b:counts)if(b)cells[j++]=b;
            size+=parts-1;
            i=-1;
            break;
        }
    }
    Row result{};
    if(size==n){
        for(int i=0;i<n;++i){
            int y=g[first(cells[i])];
            for(int j=0;j<n;++j)if(cells[j]&y)result[i]|=1<<j;
        }
        return result;
    }
    int j=-1;
    for(int i=0;i<size;++i)
        if(pc(cells[i])>=2&&(j<0||pc(cells[i])<pc(cells[j])))j=i;
    int cell=cells[j],tried=0;
    for(int i=size;i>j;--i)cells[i]=cells[i-1];
    result.fill(1<<Max);
    for(int t=cell;t;){
        int v=takebit(t);
        bool twin=false;
        for(int u=tried;u;){
            int w=takebit(u);
            if(!((g[v]^g[w])&~((1<<v)|(1<<w))))twin=true;
        }
        if(twin)continue; // the transposition is an automorphism
        tried|=1<<v;
        cells[j]=1<<v;cells[j+1]=cell^cells[j];
        result=min(result,canonical(cells,size+1));
    }
    return result;
}

bool possible(int left){
    int d[Max+1]={},sum=0;
    for(int y=left;y;){
        int v=takebit(y),z=cap-pc(g[v]);
        if(z<0||z>=pc(left))return false;
        ++d[z]; sum+=z;
    }
    if(sum&1)return false;
    int cnt=0,edges=0;
    for(int i=cap;i>0;--i)if(d[i]){
        cnt+=d[i];edges+=i*d[i];
        int high=cnt*(cnt-1);
        for(int j=1;j<i;++j)high+=min(cnt,j)*d[j];
        if(edges>high)return false;
    }
    return true;
}

// First finish the deficient clique. Thereafter all degrees are prescribed.
// Among unfinished ordinary vertices with equal current neighbourhoods
// it is sufficient to choose a count, always taking a prefix of the cell.
void grow(int left){
    if(!left){
        found.insert(canonical(Row{full},1));
        return;
    }
    const int low=left&deficient;
    if(!low&&!possible(left))return;
    int cells[Max+1]={},size=0;
    for(int u=left&~deficient;u;){
        int x=takebit(u),c=0;
        if(pc(g[x])==cap)continue;
        while(c<size && g[x]!=g[first(cells[c])])++c;
        cells[c]|=1<<x;
        if(c==size)++size;
    }
    int v;
    if(low)v=first(low);
    else if(!size){grow(0);return;}
    else{
        int c=0;
        for(int j=1;j<size;++j)
            if(pc(cells[j])<pc(cells[c]))c=j;
        v=takebit(cells[c]);
        if(!cells[c])cells[c]=cells[--size];
    }
    left^=1<<v;
    const int want=cap-int(low!=0)-pc(g[v]);
    int avail=0;
    for(int j=0;j<size;++j)avail+=pc(cells[j]);
    auto choose=[&](auto&& self,int j,int need,int remaining,int bits)->void{
        if(need<0||(!low&&need>remaining))return;
        if(j==size||!need){
            g[v]|=bits;
            for(int u=bits;u;)g[takebit(u)]|=1<<v;
            grow(left);
            for(int u=bits;u;)g[takebit(u)]^=1<<v;
            g[v]^=bits;
            return;
        }
        int t=cells[j];
        remaining-=pc(t);
        for(;;){
            self(self,j+1,need,remaining,bits);
            if(!t||!need)break;
            bits|=1<<takebit(t);
            --need;
        }
    };
    choose(choose,0,want,avail,0);
}


// Remove the coordinates of edges incident with vertex 0. This is injective
// on the binary cycle space since all vertex degrees there are even.
using Mask=uint64_t;
Mask code[Max][Max];
struct Span {
    Mask anchor=0,pivot[64]{};
    int dimension=0;
    void insert(Mask x){
        assert(x);
        if(!anchor){anchor=x;return;}
        x^=anchor;
        while(x){
            int j=__builtin_ctzll(x);
            if(!pivot[j]){pivot[j]=x;++dimension;return;}
            x^=pivot[j];
        }
    }
};

Row complement(const Row& x){
    Row a{};
    for(int i=0;i<n;++i)a[i]=x[i]^full^(1<<i);
    return a;
}
int size_of(const Row& a){
    int cnt=0;
    for(int x:a)cnt+=pc(x);
    return cnt/2;
}

int rank_of(const Row& a,int bound){
    Span span;
    // Spread the first attempts over different initial paths. A fixed
    // prefix forces coordinates to agree, so searching a single long
    // branch first can waste nearly all the time. The unrestricted pass
    // below is still used if this shortcut falls short.
    int left_to_try=0;
    auto walk=[&](auto&& self,int begin,int u,int left,Mask path)->void{
        if(!left){
            if(u>begin&&(a[u]&1)){
                span.insert(path);
                if(left_to_try>0)--left_to_try;
            }
            return;
        }
        if(!(left&a[0]&~((1<<(begin+1))-1)))return;
        for(int t=a[u]&left;t&&left_to_try&&span.dimension<bound;){
            int v=takebit(t);
            self(self,begin,v,left^(1<<v),path|code[u][v]);
        }
    };
    if(n>=8){
        for(int t=a[0];t&&span.dimension<bound;){
            int i=takebit(t);
            for(int s=a[i]&~1;s&&span.dimension<bound;){
                int j=takebit(s);
                for(int q=a[j]&~(1|(1<<i));q&&span.dimension<bound;){
                    int h=takebit(q);
                    int left=full^1^(1<<i)^(1<<j)^(1<<h);
                    left_to_try=2;
                    walk(walk,i,h,left,code[i][j]|code[j][h]);
                }
            }
        }
    }
    left_to_try=-1; // exhaustive if the upper bound was not attained
    for(int t=a[0];t&&span.dimension<bound;){
        int i=takebit(t);
        walk(walk,i,i,full^1^(1<<i),0);
    }
    assert(span.anchor);
    return span.dimension;
}

bool half_independent(const Row& a){
    // Every member of such a set has exactly the other half as neighbours.
    for(int i=0;i<n;++i)if(pc(a[i])==n/2){
        int t=full^a[i];
        while(t&&a[first(t)]==a[i])t&=t-1;
        if(!t)return true;
    }
    return false;
}
bool two_cut(const Row& a){
    for(int i=1;i<n;++i)for(int j=0;j<i;++j){
        int unseen=full^(1<<i)^(1<<j);
        int todo=unseen&-unseen;
        while(todo){
            int v=takebit(todo);
            unseen^=1<<v;
            todo=(todo|a[v])&unseen;
        }
        if(unseen)return true;
    }
    return false;
}

enum Kind { Half, Cut, Prism, Ordinary };
struct Record {
    int count=0,low=1000,high=-1;
    void account(int rank){++count;low=min(low,rank);high=max(high,rank);}
};
using Table=array<Record,4>;
Kind verify(const Row& x,Table& table){
    const int k=n/2;
    Row a=complement(x);
    for(int i=0;i<n;++i){
        assert(!(a[i]&(1<<i))&&pc(a[i])>=k);
        for(int j=0;j<i;++j)assert((a[i]>>j&1)==(a[j]>>i&1));
    }
    int m=size_of(a);
    // At n=6 cubicity makes the complement 2-regular. The disjoint
    // triangles give K3,3 (already tested). The 6-cycle gives the prism.
    Kind kind=half_independent(a)?Half:two_cut(a)?Cut:
              (n==6&&m==9)?Prism:Ordinary;
    int expected=kind==Half?(k==2?0:(k-1)*(k-1)):
                 kind==Cut?k*k-k-4:kind==Prism?2:m-n;
    // A connected nonbipartite host has even cycle subspace of
    // dimension m-n. With an independent half all tours lie in K(k,k).
    int rank=rank_of(a,kind==Half?(k-1)*(k-1):m-n);
    if(rank!=expected){
        cerr<<"unexpected "<<n<<" "<<m<<" "<<kind<<" "<<rank<<" "<<expected<<" rows";
        for(int i=0;i<n;++i)cerr<<" "<<a[i];
        cerr<<endl;
        abort();
    }
    table[kind].account(rank);
    return kind;
}
void report(const Table& t){
    const char* names[]={"half","cut","prism","ordinary"};
    for(int kind=0;kind<4;++kind){
        const Record& z=t[kind];
        cout<<"  "<<names[kind]<<" "<<z.count;
        if(z.count)cout<<" ranks "<<z.low<<" "<<z.high;
        cout<<endl;
    }
}

void run(){
    int ix=0;
    full=(1<<n)-1;cap=n/2-1;
    for(int i=2;i<n;++i)for(int j=1;j<i;++j)
        code[i][j]=code[j][i]=Mask(1)<<ix++;
    assert(ix<=64);
    set<Row> seeds;
    cout<<"n "<<n<<" minimal by deficient size";
    for(int s=0;s<=cap;++s){
        deficient=(1<<s)-1;
        g.fill(0);
        for(int i=0;i<s;++i)g[i]=deficient^(1<<i);
        found.clear();
        grow(full);
        cout<<" "<<found.size();
        seeds.merge(found);
        assert(found.empty());
    }
    cout<<" total "<<seeds.size()<<endl;

    if(n<=10){
        // Delete complement edges in every possible order. The next
        // bucket gets all children up to isomorphism.
        vector<set<Row>> buckets(n*cap/2+1);
        for(const Row& x:seeds)buckets.at(size_of(x)).insert(x);
        long long total=0;
        Table table{};
        for(int m=int(buckets.size())-1;m>=0;--m){
            for(const Row& x:buckets[m]){
                verify(x,table);++total;
                for(int i=1;i<n;++i)for(int t=x[i]&((1<<i)-1);t;){
                    int j=takebit(t);
                    g=x;
                    g[i]^=1<<j;g[j]^=1<<i;
                    buckets.at(m-1).insert(canonical(Row{full},1));
                }
            }
        }
        cout<<"all "<<total<<endl;
        report(table);
    }else{
        Table table{},extra{};
        for(const Row& x:seeds){
            Kind kind=verify(x,table);
            if(kind==Ordinary)continue;
            Row y=x;
            // One representative for the first escape from each
            // exceptional family. Symmetry permutes all such choices.
            if(kind==Half){
                int a=x[0]|1,b=full^a;
                assert(pc(a)==n/2&&size_of(x)==n*(n/2-1)/2);
                for(int t:{a,b}){
                    int i=takebit(t),j=first(t);
                    y[i]^=1<<j;y[j]^=1<<i;
                }
            }else{
                assert(kind==Cut);
                int v=0;
                while(v<n&&pc(x[v])!=cap)++v;
                assert(v<n);
                int w=first(x[v]);
                y[v]^=1<<w;y[w]^=1<<v;
            }
            assert(verify(y,extra)==Ordinary);
        }
        cout<<"minimal "<<seeds.size()<<endl;
        report(table);
        assert(table[Half].count==1&&table[Cut].count==1);
        cout<<"first ordinary extensions "<<extra[Ordinary].count
            <<" ranks "<<extra[Ordinary].low<<" "<<extra[Ordinary].high<<endl;
    }
}
int main(){
    for(n=4;n<=Max;n+=2)run();
    cout<<"all ranks verified"<<endl;
}
