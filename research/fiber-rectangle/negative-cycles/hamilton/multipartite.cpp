// Enumerate simple circles once by minimum starting vertex and orientation.
// Compile: g++ -O3 -std=c++17 multipartite.cpp -o multipartite
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
constexpr int maxn=11;
U edge(int u, int v){
    if(u<v)swap(u,v);
    return U(1)<<(u*(u-1)/2+v);
}
struct space{
    U rows[64]{},ref=0;
    int dim=0;
    long long count=0;
    void add(U m){
        if(!count)ref=m;
        count++;m^=ref;
        while(m){int bit=__builtin_ctzll(m);
            if(!rows[bit]){rows[bit]=m;dim++;break;}m^=rows[bit];
        }
    }
};
int cases=0,tests=0,errors=0;
void check(const vector<int>& sizes){
    if(sizes.size()<2)return;
    int type[maxn]{},n=0,m=0;
    for(int i=0;i<(int)sizes.size();i++){
        m+=n*sizes[i];
        for(int j=0;j<sizes[i];j++)type[n++]=i;
    }
    int r=m-n+1-(sizes.size()>2);
    space C[maxn+1];
    auto go=[&](auto&& f,int u,int first,int v,int mask,int k,U path)->void{
        if(k>=3&&v>first&&type[u]!=type[v])C[k].add(path^edge(u,v));
        for(int w=u+1;w<n;w++)if(((mask>>w)&1)==0&&type[w]!=type[v])
            f(f,u,first,w,mask|(1<<w),k+1,path^edge(v,w));
    };
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(type[i]!=type[j])
        go(go,i,j,j,(1<<i)|(1<<j),2,edge(i,j));
    bool yes=true;
    for(int i=3;i<=n;i++)if(C[i].count){
        tests++;
        if(C[i].dim!=r)yes=false;
    }
    bool conject=(sizes.size()==2)?(sizes[0]!=2||sizes[1]!=2):
                   (2*sizes[0]<n||(sizes.size()==3&&sizes[1]==1&&sizes[0]!=2));
    if(yes!=conject){
        ++errors;cout<<"Mismatch ";for(int z:sizes)cout<<z<<",";
        cout<<" target "<<r<<", observed";for(int i=3;i<=n;i++)if(C[i].count)cout<<" "<<i<<":"<<C[i].dim;
        cout<<endl;
    }
    cases++;
}
int main(){
    vector<int> P;
    auto loop=[&](auto&& f,int n,int last)->void{
        if(n==0)check(P);
        for(int x=min(n,last);x>=1;--x){P.push_back(x);f(f,n-x,x);P.pop_back();}
    };
    for(int n=3;n<=maxn;n++){
        loop(loop,n,n);
        cout<<"through "<<n<<" partitions "<<cases<<" length checks "<<tests<<" mismatches "<<errors<<endl;
    }
    if(errors)return 1;
    cout<<"PASS\n";
}
