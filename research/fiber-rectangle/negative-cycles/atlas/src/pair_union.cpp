// All K>0 with the other two inner products zero. C++17.
// Each block B is formed from (K,i,j), then exact (A,W) are sorted.
// Report all fibres once using K >= max(2|t2|,2|t3|) at z=0, and K >= z when i=j.
#include <cassert>
#include <iostream>
#include <vector>
#include <map>
#include <algorithm>
#include <cstdlib>
using namespace std;
using ll=long long;
static ll tri(int a){return ll(a+1)*(a+2)/2;}
struct Start{int B,k,i,j;};
struct Cell{int A,W;
    bool operator < (const Cell& v) const {
        return A!=v.A?A<v.A:W<v.W;
    }
    bool operator == (const Cell&v)const{return A==v.A&&W==v.W;}
};
static void test(int n){
    assert(n>=6 && n<=600 && n%2==0);
    vector<Start> ids;
    ll total=0;
    for(int k=4-n%4;k<=n;k+=4){
        int a=(n+k)/4,b=(n-k)/4;
        total+=(tri(a)*tri(b)+ll(1+a/2)*(1+b/2))/2;
        for(int i=0;i<=a;i++)for(int j=0;j<=b;j++)
            ids.push_back({k*(i*i-j*j),k,i,j});
    }
    sort(ids.begin(),ids.end(),[](const Start&x,const Start&y){return x.B<y.B;});
    ll skipped=0;
    vector<Cell> block;
    map<int,ll> hist;
    int zmax=0,regular=0;
    for(size_t off=0,end=0;off<ids.size();off=end){
        int B=ids[off].B;
        while(end<ids.size() && ids[end].B==B)++end;
        block.clear();
        for(size_t p=off;p<end;p++){
            auto [key,k,i,j]=ids[p]; (void)key;
            int u=(n+k)/4-i,v=(n-k)/4-j;
            for(int l=-u;l<=u;l+=2){
                for(int r=-v;r<=v && r<=l;r+=2){
                    int z=2*(l-r),h=2*(l+r);
                    if(!z && h<0)continue;
                    if((!z && k<2*(i+j)) || (i==j && z>k)){++skipped;continue;}
                    int A=(k*k+z*z)/2+4*(i*i+j*j);
                    int W=3*h*h-2*k*z*h;
                    block.push_back({A,W});
                }
            }
        }
        sort(block.begin(),block.end());
        for(size_t l=0,r=0;l<block.size();l=r){
            while(r<block.size() && block[r]==block[l])++r;
            int m=int(r-l);
            hist[m]++;
            if(!B && block[l].W==0)zmax=max(zmax,m);else regular=max(regular,m);
        }
    }
    ll I=0,V=0;
    for(auto [m,f]:hist){I+=m*f;V+=f;}
    assert(I+skipped==total);
    assert(zmax==0 || n%4==0);
    cout<<n<<" "<<I<<" "<<V<<" "<<hist[1]<<" "<<max(regular,zmax)<<" "<<zmax<<" "<<regular<<" "<<skipped;
    for(auto [m,f]:hist)if(f)cout<<" "<<m<<":"<<f;
    cout<<endl;
}
int main(int argc,char**argv){
    cout<<"n I V unique max zero_max other_max redundant histogram"<<endl;
    if(argc==1){
        for(int n=6;n<=100;n+=2)test(n);
        for(int n:{120,122,160,162,200,202,240,242,288,290,360,362}) test(n);
    }else for(int i=1;i<argc;i++)test(atoi(argv[i]));
}
