// Enumerate possible endpoint restrictions at a marked vertex.
// Delete the vertex first, then restrict the endpoint graph to its chosen neighbors.
#include "small_graphs.hpp"
#include <utility>

static constexpr int Bound=10;

struct Search{
    Graph g;
    int n,all,links[M]{};
    explicit Search(int n,U mask):g(n,mask),n(n),all(g.vertices()){}
    void dfs(int a,int x,int left){
        if(!left){ links[a]|=1<<x;links[x]|=1<<a;return; }
        for(int z=g.N[x]&left;z;z&=z-1)dfs(a,bit(z),left^(1<<bit(z)));
    }
    bool nonbip(int s) const {
        int col[Bound]={};
        for(int z=s;z;z&=z-1){
            int a=bit(z);
            if(col[a])continue;
            col[a]=1;
            int q=1<<a;
            while(q){
                int i=bit(q);q&=q-1;
                for(int m=links[i]&s;m;m&=m-1){
                    int j=bit(m);
                    if(col[j]==col[i])return true;
                    if(!col[j]){col[j]=-col[i];q|=1<<j;}
                }
            }
        }
        return false;
    }
    unsigned search(){
        int leaves=0;
        for(int i=0;i<n;++i){
            if(!g.N[i])return 0;
            leaves+=count(g.N[i])==1;
        }
        // If there is a leaf, every endpoint pair contains it.
        if(leaves)return 0;
        for(int i=0;i<n;++i)dfs(i,i,all^(1<<i));
        int active=0;
        for(int i=0;i<n;++i)if(links[i])active|=1<<i;
        if(count(active)<6)return 0;
        // Any two nonbipartite components give a set A of at most n/2
        // vertices with both A and the complement of N[A] nonbipartite.
        for(int A=active;A;A=(A-1)&active){
            int k=count(A);
            if(k<3||2*k>n)continue;
            int B=active^A;
            for(int a=A;a;a&=a-1)B&=~links[bit(a)];
            if(count(B)>=3&&nonbip(A)&&nonbip(B))return A|(B<<n);
        }
        return 0;
    }
};
int main(int argc,char **argv){
    int last=argc>1?atoi(argv[1]):9;
    assert(last>=6&&last<=Bound);
    const unsigned totals[]={0,1,2,4,11,34,156,1044,12346,274668,12005168};
    vector<U> prev{0};
    for(int n=2;n<=last;++n){
        unordered_set<U> pool;
        for(U id:prev) {
            Graph h(n-1,id);
            int d=h.maxdeg();
            for(int s=0;s<=h.vertices();++s){
                if(count(s)<d)continue;
                Graph g=h.add(s);
                if(g.maxdeg()==count(s))pool.insert(g.canonical());
            }
        }
        assert(pool.size()==totals[n]);
        prev.assign(pool.begin(),pool.end());
        unordered_set<U>().swap(pool);
        sort(prev.begin(),prev.end());
        if(n<6)continue;
        int found=0;
        for(U id:prev) {
            auto ans=Search(n,id).search();
            if(ans && ++found<=3)
              cout<<" witness "<<id<<" sets "<<(ans&((1<<n)-1))<<" "<<(ans>>n)<<endl;
        }
        cout<<"deleted order "<<n<<" graphs "<<prev.size()<<" two odd components possible "<<found<<endl;
    }
}
