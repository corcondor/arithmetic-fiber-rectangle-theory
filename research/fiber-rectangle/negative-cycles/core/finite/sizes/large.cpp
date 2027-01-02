// Positive, fixed-point recursion. Build with GCC or Clang, -O3 -std=c++17.
// The rational error and range certificates are in certify.py.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
using U = unsigned __int128;
using namespace std;
void show(U x) {
    if (x>=10) show(x/10);
    cout<<char('0'+x%10);
}
constexpr U scale(){
    U x=1;
    for(int i=0;i<31;i++)x*=10;
    return x;
}
template<int d> struct Paths{
    int n;
    array<int,d> cap,q;
    array<size_t,d> stride;
    vector<U> v;
    template<int i> inline void visit(size_t j,int t,int s,array<int,d>& m){
        if constexpr(i<d){
            for(int b=0;b<=cap[i];b++){
                m[i]=b;
                visit<i+1>(j+(i?b*stride[i]:0),t+b,s+b*q[i],m);
            }
        } else {
            if(t==0){v[0]=scale();return;}
            U a=m[0]*v[j];
            for(int l=1;l<d;l++)
                if(m[l])a+=m[l]*v[j-stride[l]];
            if(t==n)v[j]=a/n;
            else v[j]=(a*(n-t))/(t*(n-t)+s);
        }
    }
    void run(int h,int N,int sign,const vector<pair<int,int>>& bins){
        n=N;
        assert(bins.size()==d);
        size_t len=1;
        for(int i=d-1;i>=0;i--){
            cap[i]=bins[i].first; q[i]=bins[i].second;
            stride[i]=len;
            len*=(cap[i]+1);
        }
        v.resize(stride[0]);
        array<int,d> m{};
        visit<0>(0,0,0,m);
        cout<<h<<" "<<n<<" "<<sign<<" "<<len<<" ";
        show(v.back());
        cout<<endl;
    }
};
int main(){
    for(auto [h,n]:vector<pair<int,int>>{{4,9},{6,33},{8,129},{10,512},{10,513}})
        for(int sign:{1,-1}){
            vector<pair<int,int>> bins;
            int c=1;
            int z=n-(1<<(h-1));
            for(int i=0;i<=h;i++){
                if((((i+h/2)&1)?-1:1)==sign){
                    if(i==h/2)z+=c;
                    else bins.push_back({c,h-2*i});
                }
                c=c*(h-i)/(i+1);
            }
            if(z)bins.push_back({z,0});
            sort(bins.rbegin(),bins.rend());
            switch(bins.size()){
#define VISIT(D) case D:Paths<D>().run(h,n,sign,bins);break
                VISIT(3);VISIT(4);VISIT(5);VISIT(6);VISIT(7);
                default:return 2;
            }
        }
}
