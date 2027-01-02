// Enumerate all t-subsets of each group, reusing each common CRT prefix.
// Build with c++ -O3 -std=c++17 groups.cpp -o groups -lgmpxx -lgmp
#include <cassert>
#include <iostream>
#include <vector>
#include <gmpxx.h>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using Z=mpz_class;
using V=vector<Z>;
int b,t;
Z bound,good;
V mods;
vector<V> inv, rems;
long long total,small;
void visit(int start,int depth,const Z& x,const Z& Q){
    // For each i >= start, x+Q*u matches residue i iff u=rems[depth][i] mod mods[i].
    auto &u=rems[depth];auto &v=rems[depth+1];
    for(int i=start;i<=b-(t-depth);i++){
        Z y=x+Q*u[i], M=Q*mods[i];
        if(depth+1==t){
            total++;
            assert(M>bound && y>=0 && y<M);
            if(y>0 && y<=bound){
                small++;
                assert((y*(y+1))%good!=0);
            }
            continue;
        }
        for(int j=i+1;j<b;j++){
            v[j]=((u[j]-u[i])*inv[i][j])%mods[j];
            if(v[j]<0)v[j]+=mods[j];
        }
        visit(i+1,depth+1,y,M);
    }
}
int main(){
    int blocks;
    cin>>bound>>good>>blocks;
    assert(cin&&good>1&&bound>1);
    for(int block=0;block<blocks;block++){
        cin>>b>>t;
        assert(cin && b>=t&&t>0&&b<=40);
        mods=V(b);inv=vector<V>(b,V(b));rems=vector<V>(t+1,V(b));
        for(int j=0;j<b;j++){
            cin>>mods[j]>>rems[0][j];
            assert(cin&&0<rems[0][j]&&rems[0][j]<mods[j]);
            for(int i=0;i<j;i++){
                int ok=mpz_invert(inv[i][j].get_mpz_t(),mods[i].get_mpz_t(),mods[j].get_mpz_t());
                assert(ok);
            }
        }
        total=small=0;
        visit(0,0,0,1);
        cout<<total<<" "<<small<<endl;
    }
}
