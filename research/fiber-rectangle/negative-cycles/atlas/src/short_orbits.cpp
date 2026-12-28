// Generate the counts for every orbit, independently of dual_sets.cpp.
// Input: results/phase_orbits.txt.  Output: support, size and odd counts.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using U=uint32_t;
static U table[3][4][256];
int main(){
    map<int,vector<U>> modes;
    string line;
    while(getline(cin,line)){
        if(!line.empty() && line[0]!='#'){
            int m; U x,f,t;
            istringstream s(line);
            s>>m>>x>>f>>t;
            assert(s&&m>=2&&m<=5&&!(f&1));
            modes[m].push_back(f);
        }
    }
    assert(modes.size()==4);
    for(auto [m,fs]:modes){
        int q=1<<m;
        for(int j=0;j<3;j++)for(int k=0;k<4;k++)for(int a=1;a<256;a++){
            int v=8*k+__builtin_ctz(a);
            if(v>=q)continue;
            int w=j==0?(v>>1)+((v&1)<<(m-1)):j==1?(v&~3)|((v&1)<<1)|((v&2)>>1):v^((v&1)<<1);
            table[j][k][a]=table[j][k][a&(a-1)]|(U(1)<<w);
        }
        vector<bool> seen(uint64_t(1)<<(q-1));
        vector<U> orbit;
        for(int h=3;h<=min(q-1,10);h++){
            int masks=0,used=0;
            auto visit=[&](U seed){
                masks++;
                assert(!(seed&1)&&__builtin_popcount(seed)==h);
                if(seen[seed>>1])return;
                seen[seed>>1]=true;
                orbit.clear();orbit.push_back(seed);
                for(size_t i=0;i<orbit.size();i++){
                    U x=orbit[i];
                    for(int j=0;j<3;j++){
                        U y=0;
                        for(int k=0;k<4;k++)y|=table[j][k][(x>>(k*8))&255];
                        if(!seen[y>>1]){
                            seen[y>>1]=true;
                            orbit.push_back(y);
                        }
                    }
                }
                used+=orbit.size();
                cout<<m<<" "<<h<<" "<<seed<<" "<<orbit.size();
                for(U f:fs){
                    int c=0;
                    for(U x:orbit)c+=__builtin_parity(x&f);
                    cout<<" "<<c;
                }
                cout<<endl;
            };
            auto gen=[&](auto self,int need,int a,U x,int v)->void{
                if(need==1){if(v>=a)visit(x|(U(1)<<v));return;}
                for(int i=a;i<=q-need;i++)self(self,need-1,i+1,x|(U(1)<<i),v^i);
            };
            gen(gen,h,1,0,0);
            assert(masks==used);
        }
    }
}