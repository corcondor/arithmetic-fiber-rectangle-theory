// Exact pruning of sums of up to cap nonzero base-eleven digits.
// Run with the tables produced by sparse.py. 64-bit intermediates.
#include <algorithm>
#include <cstdlib>
#include <cassert>
#include <iostream>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
using L=long long;
constexpr int K=9;
constexpr int H[]={12,24,48,240};
constexpr int levels=sizeof(H)/sizeof(int);
struct Test{
    int p;vector<int> res;
    vector<int> pw;
    vector<char> ok;
};
vector<Test> Q[levels];
int cap, digit[12],slot[levels][K], val[K];
L counts[levels][K+1],size12;
vector<vector<vector<int>>> parts[K+1];
void prepare(int n,int left,vector<int>& a,int floor,int sum){
    if(!left){parts[n][sum].push_back(a);return;}
    for(int u=floor;u<=10;u++){
        a.push_back(u);
        prepare(n,left-1,a,u,sum+u);
        a.pop_back();
    }
}
void lift(int level,int n,int j,int sum){
    const Test& first=Q[level][0];
    if(j<n){
        for(int b=slot[level-1][j];b<H[level];b+=H[level-1]){
            if(j&&slot[level-1][j-1]==slot[level-1][j]&&val[j-1]==val[j]&&b<slot[level][j-1])continue;
            slot[level][j]=b;
            lift(level,n,j+1,sum+val[j]*first.pw[b]);
        }
        return;
    }
    if(!first.ok[sum%first.p])return;
    for(int i=1;i<int(Q[level].size());i++){
        const auto& q=Q[level][i];
        int v=0;
        for(int m=0;m<n;m++)v+=q.pw[slot[level][m]]*val[m];
        if(!q.ok[v%q.p])return;
    }
    counts[level][n]++;
    if(level+1<levels)lift(level+1,n,0,0);
    else if (n) {
        cout<<"survivor";
        for(int u=0;u<n;u++)cout<<" "<<slot[level][u]<<" "<<val[u];
        cout<<'\n';
    }
}
int spare[13][K+1];
// Cost of carrying from positions i..11, returning to carry c0.
void unfold(int i,int c,int c0,int n){
    if(i==12){
        assert(c==c0);
        counts[0][n]++;
        lift(1,n,0,0);
        return;
    }
    for(int d=0;d<=cap;d++){
        int x=digit[i]+11*d-c;
        if(x>10*(cap-n))break;
        if(x<0)continue;
        for(int r=(x+9)/10;r<=min(x,cap-n-spare[i+1][d]);r++){
            for(auto& part:parts[r][x]){
                for(int m=0;m<r;m++){
                    slot[0][n+m]=i;
                    val[n+m]=part[m];
                }
                unfold(i+1,d,c0,n+r);
            }
        }
    }
}
void solve(L y){
    ++size12;
    int weight=0;
    for(int i=0;i<12;i++){
        digit[i]=int(y%11);y/=11;
        weight+=digit[i]!=0;
    }
    assert(y==0);
    if(weight>cap)return;
    for(int c0=0;c0<=cap;c0++){
        for(int c=0;c<=cap;c++)spare[12][c]=c==c0?0:cap+1;
        for(int i=11;i>=0;i--)for(int c=0;c<=cap;c++){
            int best=cap+1;
            for(int d=0;d<=cap;d++){
                int x=digit[i]+11*d-c;
                if(x<0)continue;
                best=min(best,(x+9)/10+spare[i+1][d]);
            }
            spare[i][c]=best;
        }
        if(spare[0][c0]<=cap)unfold(0,c0,c0,0);
    }
}
void crt(int i,L a,L m,L M){
    if(i==int(Q[0].size())){
        assert(M%m==0);
        for(;a<M;a+=m)solve(a);
        return;
    }
    auto& q=Q[0][i];
    for(int b:q.res){
        L z=a;
        while(z%q.p!=b)z+=m;
        assert(z<m*q.p);
        crt(i+1,z,m*q.p,M);
    }
}
int main(int argc,char**argv){
    assert(argc==2); cap=atoi(argv[1]);assert(cap>=1&&cap<=K);
    vector<int>a;
    for(int j=0;j<=cap;j++){
        parts[j].resize(10*cap+1);
        prepare(j,j,a,1,0);
    }
    int n;cin>>n;
    while(n--){
        int k,p,size;cin>>k>>p>>size;
        assert(cin&&k>=0&&k<levels&&p>=5&&p<10000&&size>0);
        Test t{p};t.res.resize(size);t.pw.resize(H[k]);t.ok.resize(p);
        for(int &x:t.res){cin>>x;assert(cin&&x>=0&&x<p);t.ok[x]=1;}
        int z=1;
        for(int &x:t.pw){x=z;z=z*11%p;}
        assert(z==1);
        Q[k].push_back(t);
    }
    for(auto &tests:Q){
        assert(!tests.empty());
        sort(tests.begin(),tests.end(),[](const Test&u,const Test&v){return u.res.size()*v.p<v.res.size()*u.p;});
    }
    L M=1;for(int i=0;i<12;i++)M*=11;
    crt(0,0,1,M-1);
    cout<<"residue candidates mod 11^12-1 "<<size12<<endl;
    for(int i=0;i<levels;i++){
        cout<<"period "<<H[i];
        for(int j=0;j<=cap;j++)cout<<' '<<counts[i][j];
        cout<<endl;
    }
}
