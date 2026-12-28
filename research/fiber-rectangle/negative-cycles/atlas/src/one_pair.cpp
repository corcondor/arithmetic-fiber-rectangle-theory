// K4,n: conditional count for pairwise inner products (K,0,0), K>0.
// Key (i^2-j^2,Z^2+4i^2) fixes the first two cycle counts. Count H by
// reflection on singleton blocks and explicitly merge every other block.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <map>
using namespace std;
using ll = long long;
static ll sq(ll n){return n*n;}
static ll tri(ll s){return (s+1)*(s+2)/2;}
static ll sw(int n,int k){
    int a=(n+k)/4,b=(n-k)/4;
    ll total=0;
    for(int d=1;d<=a+b;++d){
        if(k*d%3)continue;
        int u=a-k*d/3-d,v=b-abs(k*d/3-d);
        if(min(u,v)<=0)break;
        for(int q=1;q<=min(u,v);++q)
            total+=ll(1+(u-q)/2)*(1+(v-q)/2);
    }
    return total;
}
struct Indices {int diff,i,j;};
struct Record{int norm,z,lo,hi;};
static void test(int n,int k){
    assert(n>4 && n<=5000 && k>=2 && k<=n && (n-k)%4==0 && k%2==0);
    const int a=(n+k)/4,b=(n-k)/4;
    vector<Indices> ids;
    for(int i=0;i<=a;++i) for(int j=0;j<=b;++j)
        ids.push_back({i*i-j*j,i,j});
    sort(ids.begin(),ids.end(),[](const Indices&x,const Indices&y){return x.diff<y.diff;});
    map<int,ll> hist;
    ll pairs=0, other=0, checks=0;
    vector<Record> data;
    vector<ll> keys;
    for(size_t off=0,to=0;off<ids.size();off=to){
        while(to<ids.size() && ids[to].diff==ids[off].diff)++to;
        data.clear();
        for(size_t p=off;p<to;p++){
            auto [df,i,j]=ids[p];(void)df;
            const int u=a-i,v=b-j;
            for(int z=(u+v)%2;z<=u+v;z+=2){
                int lmin=z==0?u%2:max(-u,z-v);
                int lmax=min(u,z+v);
                assert(lmax>=lmin && (lmax-lmin)%2==0);
                data.push_back({z*z+4*i*i,z,2*lmin-z,2*lmax-z});
            }
        }
        if(to-off>1)
            sort(data.begin(),data.end(),[](const Record&x,const Record&y){return x.norm<y.norm;});
        for(size_t l=0,r=0;l<data.size();l=r){
            while(r<data.size() && data[r].norm==data[l].norm)++r;
            keys.clear();
            ll cnt=0,pair_count=0;
            for(size_t p=l;p<r;++p){
                auto [norm,z,lo,hi]=data[p];(void)norm;
                cnt+=1+(hi-lo)/4;
                if(k*z%3==0){
                    const int sum=2*k*z/3;
                    if((sum-2*lo)%4==0){
                        int f=max(lo,sum-hi),g=min(hi,sum-lo);
                        if(f<=g)pair_count+=(1+(g-f)/4)/2;
                    }
                }
                if(r-l>1){
                    for(ll h=lo;h<=hi;h+=4)
                        keys.push_back(3*sq(h)-2LL*k*z*h);
                }
            }
            pairs+=pair_count;
            if(r-l==1){
                hist[1]+=cnt-2*pair_count;
                hist[2]+=pair_count;
            }else{
                checks+=cnt;
                assert(ll(keys.size())==cnt);
                sort(keys.begin(),keys.end());
                ll c=0;
                for(size_t s=0,t=0;s<keys.size();s=t){
                    while(t<keys.size() && keys[t]==keys[s])++t;
                    hist[int(t-s)]++;
                    c++;
                }
                assert(c<=cnt-pair_count);
                other+=cnt-pair_count-c;
            }
        }
    }
    ll I=0,V=0;int M=0;
    for(auto [m,f]:hist)if(f){assert(f>0);I+=m*f;V+=f;M=m;}
    assert(2*I==tri(a)*tri(b)+ll(1+a/2)*(1+b/2));
    assert(I-V==pairs+other && pairs==sw(n,k));
    cout<<n<<" "<<k<<" "<<I<<" "<<V<<" "<<hist[1]<<" "<<M<<" "<<pairs<<" "<<other<<" "<<checks;
    for(auto [m,f]:hist)if(f)cout<<" "<<m<<":"<<f;
    cout<<endl;
}
int main(int argc,char**argv){
    cout<<"n K I V unique max reflected other checked histogram"<<endl;
    if(argc>1){
        assert((argc-1)%2==0);
        for(int i=1;i<argc;i+=2)test(atoi(argv[i]),atoi(argv[i+1]));
    }else{
        for(int n=6;n<=72;n+=2)
            for(int k=2+(n%4==0?2:0);k<=n;k+=4)test(n,k);
        for(int n: {96,144,192,240,384,480,768,960,1536})
            for(int k: {2,4,6,8,10,12,18,24,36,n/3,n/2})
                if(k<=n && (k!=36 || n>108))test(n+k%4,k);
    }
}
