// Orbits of sets of nonzero labels of XOR zero.
// Does not permute the zero label with a nonzero label.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using namespace std;
using U=uint32_t;
int main(){
    for(int m=5;m<=5;m++){
        int q=1<<m;
        vector<int> index;
        for(int i=1;i<q;i++) if(i&(i-1)) index.push_back(i);
        int d=index.size();
        auto to_bits=[&](U y){
            U z=0;
            int s=0;
            for(int i=0;i<d;i++) if((y>>i)&1){z|=U(1)<<index[i];s^=index[i];}
            for(int i=0;i<m;i++) if((s>>i)&1)z|=U(1)<<(1<<i);
            return z;
        };
        auto normalize=[&](U y){
            assert(!(y&1));
            U z=0;
            for(int i=0;i<d;i++)
                if((y>>index[i])&1)z|=U(1)<<i;
            return z;
        };
        array<array<U,26>,2> L{};
        for(int j=0;j<2;j++) for(int i=0;i<d;i++){
            U a=0; int sum=0;
            for(U x=to_bits(U(1)<<i);x;x&=x-1){
                int v=__builtin_ctz(x);
                int k= j==0? ((v<<1)&(q-1))+(v>>(m-1)) : v^((v&1)<<1);
                a^=U(1)<<k; sum^=k;
            }
            assert(sum==0&&to_bits(normalize(a))==a);
            L[j][i]=normalize(a);
        }
        // Transforms are linear. Use two 13-bit chunks.
        U T[2][2][8192]={};
        for(int j=0;j<2;j++) for(int k=0;k<2;k++) for(int x=1;x<8192;x++)
            T[j][k][x]=T[j][k][x&(x-1)]^L[j][13*k+__builtin_ctz(x)];
        auto act=[&](int j,U x){return T[j][0][x&8191]^T[j][1][x>>13];};
        U h[4]={0x626e8,0x63ce0,0x66ee0,0x6aae8};
        for(int a=0;a<4;a++){assert(!(h[a]&0x10117));h[a]=normalize(h[a]);}
        U end=U(1)<<d, total=0, count=0;
        vector<uint64_t> vis((end+63)>>6);
        auto newbit=[&](U id) {
            assert(id<end);
            uint64_t& z=vis[id>>6];
            uint64_t mask=uint64_t(1)<<(id&63);
            if(z&mask)return false;
            z|=mask;
            return true;
        };
        vector<U> bfs;
        for(U i=0;i<end;i++) if(newbit(i)){
            bfs.clear(); bfs.push_back(i);
            int b[4]={};
            for(size_t k=0;k<bfs.size();k++){
                U x=bfs[k];
                for(int a=0;a<4;a++)b[a]+=__builtin_parity(h[a]&x);
                for(int j=0;j<2;j++){
                    U y=act(j,x);
                    if(k<3)assert(__builtin_popcount(to_bits(x))==__builtin_popcount(to_bits(y)));
                    if(newbit(y))bfs.push_back(y);
                }
            }
            cout<<__builtin_popcount(to_bits(i))<<" "<<to_bits(i)<<" "<<bfs.size()<<" "<<b[0]-b[1]<<" "<<b[2]-b[3]<<"\n";
            total+=bfs.size();count++;
        }
        assert(total==end && count==176);
        cout<<"# "<<m<<" "<<count<<" "<<total<<endl;
    }
    return 0;
}
