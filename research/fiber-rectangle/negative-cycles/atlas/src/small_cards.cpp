// Exact prefix sizes for unlabelled vertex-deleted NCV data.
// g++ -O3 -std=c++17 -fopenmp small_cards.cpp -o small_cards
// Run in the directory with the full 11-vertex list s11.bin.
#include "tree13.hpp"
#define NCV_CARDS_LIBRARY
#include "check_cards.cpp"
#include <tuple>
using namespace std;
struct PairKey{
    // 3..6, expressed as (length,vertex) after sorting by full vertex vector.
    array<array<uint16_t,11>,4> z{};
    U g=0;
    bool operator<(const PairKey& x)const{return tie(z,g)<tie(x.z,x.g);}
};
static Code code(int n,U v){
    return {v&((1ULL<<ix(n-1))-1),0,int(v>>ix(n-1))*2};
}
static void one(int n,vector<U> d){
    vector<PairKey> a(d.size());
    #pragma omp parallel for num_threads(2) schedule(static)
    for(int i=0;i<int(d.size());i++){
        auto& row=a[i];row.g=d[i];
        Test test(n,code(n,d[i]));
        auto s=test.shortkey();
        if(n<=8||i%4096==0)test.audit(test.evaluate().second,s);
        for(int v=0;v<n;v++)for(int j=0;j<4;j++){
            int x=s[v][j];
            assert(x>=0&&x<=65535);
            row.z[j][v]=uint16_t(x);
        }
    }
    int best=0;U left=0,right=0;
    auto witness=[&](int k,U l,U r){if(k>best){best=k;left=l;right=r;}};
    sort(a.begin(),a.end());
    vector<pair<U,U>> blocks;
    U total=0;
    cout<<"n "<<n<<" classes "<<a.size()<<endl;
    for(int k=3;k<=min(6,n-1);k++){
        U pairs=0,groups=0;
        for(U i=0,j;i<a.size();i=j){
            for(j=i+1;j<a.size();j++){
                if(!equal(a[i].z.begin(),a[i].z.begin()+k-2,a[j].z.begin()))break;
            }
            groups++;pairs+=(j-i)*(j-i-1)/2;
            if(j-i>1){
                witness(k+1,a[i].g,a[j-1].g);
                if(k==6)blocks.emplace_back(i,j);
            }
        }
        cout<<" prefix "<<k<<" vectors "<<groups<<" ties "<<pairs<<endl;
        total=pairs;
        if(!pairs)break;
    }
    for(int k=7;total&&k<n;k++){
        U pairs=0,excess=0;
        vector<pair<U,U>> follow;
        for(auto [lo,hi]:blocks){
            vector<pair<Deck,U>> sub;
            for(U i=lo;i<hi;i++){
                Test t(n,code(n,a[i].g));auto z=t.evaluate().second;t.audit(z,t.shortkey());
                for(auto& r:z)for(int j=k+1;j<=n;j++)r[j]=0;
                sub.emplace_back(z,a[i].g);
            }
            sort(sub.begin(),sub.end());
            for(U i=0,j;i<sub.size();i=j){
                for(j=i+1;j<sub.size()&&sub[j].first==sub[i].first;j++){}
                for(U u=i;u<j;u++)a[lo+u].g=sub[u].second;
                if(j-i>1){
                    follow.emplace_back(lo+i,lo+j);pairs+=(j-i)*(j-i-1)/2;excess+=j-i-1;
                    witness(k+1,sub[i].second,sub[j-1].second);
                }
            }
        }
        cout<<" prefix "<<k<<" vectors "<<a.size()-excess<<" ties "<<pairs<<endl;
        total=pairs;blocks.swap(follow);
    }
    assert(!total);
    if(best){
        Test p(n,code(n,left)),q(n,code(n,right));
        assert(!p.iso(q));auto x=p.evaluate().second,y=q.evaluate().second;
        int k=n;
        for(int v=0;v<n;v++)for(int j=3;j<k;j++)if(x[v][j]!=y[v][j])k=j;
        assert(k==best);
        cout<<" boundary "<<k<<" example "<<left<<" "<<right<<endl;
    }else cout<<" boundary 3"<<endl;
}
int main(){
    for(int n=4;n<=11;n++)one(n,n<11?parents(n):Tree::parents11());
    cout<<"PASS"<<endl;
}
