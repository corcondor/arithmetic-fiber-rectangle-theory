// Equal three pairwise row inner products K=n-4b in K_{4,n}.
// Count exact multiplicities using hexagonal norms and integer intervals.
// Also count the family with one group of four equal column counts.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using ll = long long;
using Hist = vector<ll>;
struct Triangle {int m; uint16_t i,j;};
struct Seg {int lo,hi,c;};
struct Axis {ll t,v; int r,shift;};

static void show(const string& name, int n, int k, ll labels, ll pairs, Hist H){
    ll I=0,V=0;
    int M=0;
    for(int i=1;i<(int)H.size();++i){
        assert(H[i]>=0);
        if(H[i]){I+=i*H[i];V+=H[i]; M=i;}
    }
    cout<<name<<" "<<n<<" "<<k<<" "<<labels<<" "<<pairs<<" "<<I<<" "<<V<<" "
        <<H[1]<<" "<<M;
    for(int i=1;i<=M;++i)if(H[i])cout<<" "<<i<<":"<<H[i];
    cout<<endl;
}
static void triangular(int n, int b){
    assert(n>4 && b>=0 && 3*b<=n && b<=6000);
    int a=n-3*b,K=a-b;
    assert(K!=0);
    vector<Triangle> pat;
    pat.reserve(ll(b+1)*(b+2)/2);
    for(int i=0;i<=b;i++)for(int j=0;i+j<=b;j++)
        pat.push_back({i*i+i*j+j*j,(uint16_t)i,(uint16_t)j});
    sort(pat.begin(),pat.end(),[](Triangle x,Triangle y){return x.m<y.m;});

    // Necessary conditions for a pair of x0 values at fixed T=3*x0-s.
    vector<Axis> axes[3];
    for(ll t=-3*b;t<=3*a;t++){
        ll D=K*(2*t-3*K);
        if(!D || abs(D)>3*n || (D+6*t+3*n)%12)continue;
        ll v=(D+6*t+3*n)/12;
        if(v<1 || v>2*a-1)continue;
        int r=(3-t%3)%3;
        axes[r].push_back({t,v,r,int((t+r)/3)});
    }

    Hist hist(3,0);
    auto add=[&](int j,ll z){
        assert(j>0); if(j>=(int)hist.size())hist.resize(j+2);
        hist[j]+=z;
    };
    ll labels=0,merges=0,F=0,fix=0;
    vector<pair<int,int>> events[3];
    vector<Seg> segs;
    for(size_t l=0,r;l<pat.size();l=r){
        for(auto &ev:events)ev.clear();
        int m=pat[l].m;
        for(r=l;r<pat.size() && pat[r].m==m;r++){
            auto p=pat[r];
            int lo=2*p.i+p.j,hi=3*b-p.i-2*p.j;
            assert(lo<=hi && (hi-lo)%3==0);
            auto &ev=events[lo%3];
            ev.emplace_back(lo/3,1);
            ev.emplace_back(hi/3+1,-1);
        }
        for(int res=0;res<3;res++){
            auto &ev=events[res];
            if(ev.empty())continue;
            sort(ev.begin(),ev.end());
            segs.clear();
            int prev=ev.front().first,c=0;
            for(auto [k,dc]:ev){
                if(c && k>prev){
                    segs.push_back({prev,k-1,c});
                    labels+=k-prev;
                    add(c,ll(a+1)*(k-prev));
                    if(!(a%2 || b%2) && !res && prev<=b/2 && b/2<k){
                        int d=int(sqrt(m/3));
                        int f=(3*d*d==m && d<=b/2);
                        assert((c+f)%2==0);
                        add(c,-1);
                        add((c+f)/2,2);
                        F++;
                        fix+=f;
                    }
                }
                c+=dc; prev=k;
            }
            assert(c==0);
            for(auto A:axes[res]){
                for(auto x:segs){
                    ll lo=max(0,x.lo+A.shift), hi=min(a,x.hi+A.shift);
                    hi=min(hi,(A.v-1)/2);
                    if(lo>hi)continue;
                    for(auto y:segs){
                        ll left=max(lo,A.v-min(a,y.hi+A.shift));
                        ll right=min(hi,A.v-max(0,y.lo+A.shift));
                        if(left>right)continue;
                        ll z=right-left+1;
                        add(x.c,-z);add(y.c,-z);add(x.c+y.c,z);
                        merges+=z;
                    }
                }
            }
        }
    }
    ll I=0,V=0;
    for(size_t j=1;j<hist.size();j++){
        assert(hist[j]>=0 && hist[j]%2==0);
        hist[j]/=2;I+=hist[j]*j;V+=hist[j];
    }
    assert(fix==(!(a%2 || b%2)?b/2+1:0));
    assert(I*2==ll(a+1)*(b+1)*(b+2)*(b+3)/6+fix);
    assert(V*2==ll(a+1)*labels+F-merges);
    show("tri",n,K,labels,merges,hist);
}
static void equal4(int n){
    // u=0, the other four counts sorted. Complete invariants A,B,W.
    assert(n>4 && n<=264);
    vector<array<ll,3>> v;
    for(int y=0;4*y<=n;y++){
        ll h=n-8*y;
        int X=n-4*y;
        for(int d=0;d*4<=X;d++)
        for(int c=d;d+3*c<=X;c++)
        for(int b=c;d+c+2*b<=X;b++){
            int a=X-b-c-d;
            if(a==d && a<y)continue; // both groups uniform, an exchange identifies them
            ll x=a+b-c-d,z=a-b+c-d,t=a-b-c+d;
            ll A=x*x+z*z+t*t, B=x*z*t;
            ll W=(x*x-h)*(z*z-h)+(z*z-h)*(t*t-h)+(x*x-h)*(t*t-h);
            v.push_back({A,B,W});
        }
    }
    sort(v.begin(),v.end());
    Hist H(2,0);
    for(size_t l=0,r;l<v.size();l=r){
        r=l+1; while(r<v.size() && v[r]==v[l])r++;
        if(r-l>=H.size())H.resize(r-l+1);
        H[r-l]++;
    }
    show("flat",n,0,0,0,H);
}
int main(int argc,char**argv){
    if(argc>1 && string(argv[1])=="--tests"){
        for(int n=5;n<=40;n++){
            for(int b=0;3*b<=n;b++)if(4*b!=n)triangular(n,b);
            equal4(n);
        }
    }else if(argc>1){
        for(int i=1;i<argc;i++){
            int n=stoi(argv[i]);triangular(n,n/6);if(n<=264)equal4(n);
        }
    }else{
        for(int n:{6,12,18,24,30,36,48,60,72,96,120,144,192,240,384,768,
                   1536,3072,6144,12288,24576}){
            triangular(n,n/6);if(n<=264)equal4(n);
        }
    }
}
