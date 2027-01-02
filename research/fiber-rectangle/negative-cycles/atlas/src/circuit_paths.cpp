// Exact check of all lengths in K_22 with edges missing and in K_23.
// GNU C++17, 64-bit host. No use of matchings, characters' orthogonality,
// or equivalences between different column orders in the summation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using namespace std;
using I=__int128_t;
using L=int64_t;
constexpr int r=16, maxm=22;
struct Case {
    string label;
    // Edges from x to four ordinary columns and the one or two zero columns.
    array<int,6> h;
    int first;
    int expected;
    vector<I> b;
};
string decimal(I x) {
    if(x<0) return "-"+decimal(-x);
    string s;
    do{s.push_back('0'+x%10);x/=10;}while(x);
    reverse(s.begin(),s.end());
    return s;
}
// Delete the endpoint bit (known to be one).
static inline unsigned slot(unsigned s,unsigned u) {
    unsigned mask=(1u<<u)-1;
    return (s&mask)|((s>>1)&~mask);
}
void check(int kind, vector<Case> tests) {
    const int m=(kind>=2 ? 22 : 21);
    int A[maxm][maxm]={};
    for(int i=0;i<m;i++) for(int j=0;j<i;j++) {
        int v=1;
        if(j<r && i>=r && i<r+4) v=1-2*((j>>(i-r))&1);
        if(kind==1 && j==r && i<r+4) v=0; // first leaf attaches only to zero
        if(kind==2 && j==r+1 && i<r+4) v=-1;  // the two negative edges
        if(kind==3 && j>=r && i<r+3) v=-1; // triangle among the first three ordinary columns
        A[j][i]=A[i][j]=v;
    }
    for(auto& c:tests)c.b.resize(m+2);
    // dp[S,v] sums signed paths on exactly S from a row u to v,
    // including the edge xu. Exclude the final subset from storage.
    // On at most 21 vertices and with v fixed there are at most 20! paths.
    const unsigned end=(1u<<m)-1;
    vector<L> dp(size_t(m)*(1u<<(m-1)),0);
    vector<array<I,6>> endpoint(m+1);
    for(unsigned s=1;s<=end;++s){
        int t=__builtin_popcount(s);
        for(unsigned left=s;left;left&=left-1){
            unsigned v=__builtin_ctz(left),old=s^(1u<<v);
            I z=0;
            if(!old){
                if(v<r)z=1-2*__builtin_parity(v);
            }else{
                for(unsigned a=old;a;a&=a-1){
                    unsigned u=__builtin_ctz(a);
                    L y=dp[slot(old,u)*m+u];
                    z+=A[u][v]*I(y);
                }
            }
            if(s!=end){
                assert(z>=-I(INT64_MAX) && z<=INT64_MAX);
                dp[slot(s,v)*m+v]=(L)z;
            }
            if(v>=r) endpoint[t][v-r]+=z;
        }
    }
    // Flipping just the edges from x to the 16 rows negates precisely
    // those cycles at x with one row and one column next to x.
    // The row neighbor determines an orientation, so count exactly once.
    for(auto& c:tests){
        int first=0;
        cout<<c.label<<" n="<<m+1<<" b_after-b_before lengths 3 through "<<m+1<<endl;
        for(int t=2;t<=m;t++){
            for(int v=0;v<m-r;v++) c.b[t+1]+=c.h[v]*endpoint[t][v];
            if(!first && c.b[t+1])first=t+1;
            cout<<(t==2?"":" ")<<decimal(c.b[t+1]);
        }
        cout<<endl;
        assert(first==c.first && c.b[first]==c.expected);
    }
    if(kind==2){
        cout<<"K23 signed sums by endpoints (P0 P1 Q0 Q1 W0 W1)"<<endl;
        for(int t=2;t<=m;t++){
            auto s=endpoint[t];
            cout<<t+1;
            for(auto y:s)cout<<" "<<decimal(y);
            cout<<endl;
            assert(s[4]==s[5] && s[0]+s[1]==s[2]+s[3]);
        }
    }
}
int main(){
    check(0,{{"remove one",{0,1,-1,-1,1,0},0,0,{}},
             {"restore positive",{1,1,-1,-1,1,0},9,768,{}},
             {"restore negative",{-1,1,-1,-1,1,0},9,-768,{}},
             {"all positive",{1,1,1,1,1,0},9,3840,{}}});
    check(1,{{"remove seven",{0,0,0,0,1,0},0,0,{}},
             {"connect leaves",{1,0,0,0,1,0},9,768,{}}});
    check(2,{{"two zero columns cancellation",{1,1,-1,-1,1,-1},0,0,{}},
             {"change one zero sign",{1,1,-1,-1,1,1},9,-512,{}},
             {"change one P sign",{-1,1,-1,-1,1,-1},9,1024,{}}});
    check(3,{{"first matching sum zero only",{1,1,1,1,1,-1},10,6144,{}}});
    cout<<"PASS"<<endl;
}
