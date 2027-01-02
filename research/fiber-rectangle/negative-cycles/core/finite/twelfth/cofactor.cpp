// Enumerate a superset of the small CRT representatives for each layer.
// C++17 on GCC/Clang with unsigned __int128. Assertions must be enabled.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
using Wide=unsigned __int128;
struct Entry { U key; int id; };
struct Prime {
    int p,inv;
    vector<int> v;
    void step(){for(int &x:v) x=x*inv%p;}
};
const Wide wrap=Wide(1)<<64;
void sums(vector<Entry>& out,const vector<Prime>& tab,int lo,int hi,bool left){
    out.clear();
    out.push_back({left?U(0)-tab.size():0,0});
    for(int j=lo;j<hi;++j){
        const auto& a=tab[j];
        int n=out.size();
        for(int t=int(a.v.size())-1;t>=0;--t){
            U z=U(wrap*a.v[t]/a.p);
            if(left)z=U(0)-z;
            for(int i=0;i<n;++i){
                Entry e={out[i].key+z,out[i].id+t*n};
                if(t)out.push_back(e);
                else out[i]=e;
            }
        }
    }
    sort(out.begin(),out.end(),[](Entry a,Entry b){return a.key<b.key;});
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    int period,n,mid; U width;
    cin>>period>>n>>mid>>width;
    assert(cin&&period==14400&&n==19&&mid==9&&width<(U(1)<<62));
    vector<Prime> tab(n);
    for(auto& a:tab){
        int m;
        cin>>a.p>>a.inv>>m;
        assert(cin&&a.p>1&&a.p<=10000&&a.inv>0&&a.inv<a.p&&m>=2&&m<=4);
        a.v.resize(m);
        for(int &x:a.v){cin>>x;assert(cin&&x>=0&&x<a.p);}
    }
    vector<Entry> A,B;
    for(int h=0;h<period;++h){
        sums(A,tab,0,mid,true);sums(B,tab,mid,n,false);
        assert(A.size()==15552&&B.size()==18432);
        size_t i=0;
        for(auto a:A){
            while(i<B.size() && B[i].key<a.key)++i;
            const Wide end=Wide(a.key)+width+n;
            for(size_t j=i;j<B.size()&&B[j].key<=end;++j)
                cout<<h<<" "<<a.id<<" "<<B[j].id<<"\n";
            if(end>=wrap)
                for(size_t j=0;j<B.size()&&B[j].key<=U(end-wrap);++j)
                    cout<<h<<" "<<a.id<<" "<<B[j].id<<"\n";
        }
        for(auto &a:tab)a.step();
    }
}
