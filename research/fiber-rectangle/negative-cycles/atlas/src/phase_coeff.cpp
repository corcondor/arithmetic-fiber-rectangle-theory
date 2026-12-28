// Integral signed coefficients of all nonconstant characters through length 17.
// Input: short_orbits.txt or lift_types.txt (m <= 6).  Two labelled zero columns are distinct vertices.
// Sum auxiliary column labels by orthogonality before evaluating row injections.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=__int128;
using U=uint32_t;
using LL=int64_t;
constexpr int T=17;
using vec=array<I,T+1>;
using row=array<int,12>;
using masks=array<unsigned,6>;
unordered_map<uint64_t,LL> memo;
LL falling(int n,int k){
    if(n<k)return 0;
    LL a=1;
    for(int i=0;i<k;i++)a*=n-i;
    return a;
}
LL comb(int n,int k){return falling(n,k)/falling(k,k);}
string out(I n){
    bool neg=n<0;
    if(neg)n=-n;
    string v;
    do {v=char('0'+n%10)+v;n/=10;}while(n);
    return (neg?"-":"")+v;
}
int q;
LL inject(int n,row w){
    if(!n)return 1;
    assert(n<=10 && n<=q);
    for(int i=1;i<n;i++){
        int t=w[i],j=i;
        while(j&&w[j-1]>t){w[j]=w[j-1];j--;}
        w[j]=t;
    }
    if(w[0]==0){
        int j=1;while(j<n&&!w[j])j++;
        for(int i=j;i<n;i++)w[i-j]=w[i];
        return falling(q-n+j,j)*inject(n-j,w);
    }
    if(n==1)return 0;
    uint64_t key=n;
    for(int i=0;i<n;i++)key=(key<<(q<=32?5:6))|w[i];
    auto p=memo.find(key);
    if(p!=memo.end())return p->second;
    LL ans=0;
    for(int i=0;i<n-1;){
        int j=i+1;
        while(j<n-1&&w[i]==w[j])j++;
        w[i]^=w[n-1];ans-=(j-i)*inject(n-1,w);w[i]^=w[n-1];
        i=j;
    }
    memo[key]=ans;
    return ans;
}
void change(row &w,U mask,int x){
    for(;mask;mask&=mask-1)w[__builtin_ctz(mask)]^=x;
}
struct physical {
    int k,pool;
    vector<int> ends,avail;
    array<int,6> a{},b{},len{};
    vec ans{};
    // Remaining l physical auxiliary columns are mutually distinct and avoid ends.
    I reduce(int n,row &w,int l,masks &M){
        if(l==0)return inject(n,w);
        for(int i=0;i<l;i++){
            if(!M[i]){
                swap(M[i],M[l-1]);
                I z=I(pool-l+1)*reduce(n,w,l-1,M);
                swap(M[i],M[l-1]);
                return z;
            }
            if(__builtin_popcount(M[i])!=2)continue;
            swap(M[i],M[l-1]);
            unsigned mask=M[l-1];
            // Sum over all q ordinary labels vanishes since their two rows differ.
            // Add the extra vertex labelled zero, then remove all coincidences.
            I z=0;
            int c=1;
            for(int t:ends){
                if(t==0){--c;continue;}
                change(w,mask,t);z-=reduce(n,w,l-1,M);change(w,mask,t);
            }
            if(c)z+=c*reduce(n,w,l-1,M);
            for(int t=0;t<l-1;t++){
                M[t]^=mask;z-=reduce(n,w,l-1,M);M[t]^=mask;
            }
            swap(M[i],M[l-1]);
            return z;
        }
        // Every remaining mask uses at least four rows. There can be at most two.
        assert(l<=2);
        I z=0;
        for(int i=0;i<pool;i++){
            change(w,M[0],avail[i]);
            if(l==1)z+=inject(n,w);
            else for(int j=0;j<pool;j++)if(i!=j){
                change(w,M[1],avail[j]);z+=inject(n,w);change(w,M[1],avail[j]);
            }
            change(w,M[0],avail[i]);
        }
        return z;
    }
    void weight(int l){
        // Each of k+l gaps has one row, or two boundary rows plus free interior rows.
        int g=k+l;
        for(unsigned split=0;split<(1u<<g);split++){
            int u=__builtin_popcount(split),n=g+u,h0=3*k+2*l+u;
            if(n>q||h0>T)continue;
            row w{};
            masks M{};
            int p=0,t=0,e=0;
            for(int i=0;i<k;i++){
                w[p]^=a[i];
                for(int j=0;j<=len[i];j++){
                    if((split>>e++)&1)p++;
                    if(j==len[i])w[p]^=b[i];
                    else M[t++]=3u<<p;
                    p++;
                }
            }
            assert(p==n&&t==l&&e==g);
            I z=reduce(n,w,l,M);
            if(!z)continue;
            z*=(1<<(k-1))*falling(k-1,k-1);
            for(int d=0;h0+d<=T&&d<=q-n;d++){
                if(!u&&d)break;
                I r=z*falling(q-n,d)*(u?comb(u+d-1,d):1);
                for(int h=0;h<=pool-l&&h0+d+h<=T;h++)
                    ans[h0+d+h]+=r*comb(h+k-1,h)*falling(pool-l,h);
            }
        }
    }
    void distribute(int i,int left,int l){
        if(i==k-1){
            len[i]=left;
            weight(l);
            return;
        }
        for(int j=0;j<=left;j++){
            len[i]=j;distribute(i+1,left-j,l);
        }
    }
    void pairup(int i,U todo){
        if(i==k){
            assert(!todo);
            for(int l=0;l<=pool&&3*k+2*l<=T;l++)distribute(0,l,l);
            return;
        }
        a[i]=ends[__builtin_ctz(todo)];
        todo&=todo-1;
        for(U s=todo;s;s&=s-1){
            b[i]=ends[__builtin_ctz(s)];
            pairup(i+1,todo^(s&-s));
        }
    }
    vec compute(uint64_t x,int zeros){
        for(uint64_t y=x;y;y&=y-1)ends.push_back(__builtin_ctzll(y));
        for(int i=0;i<zeros;i++)ends.push_back(0);
        for(int i=1;i<q;i++)if(!(x>>i&1))avail.push_back(i);
        for(int i=zeros;i<2;i++)avail.push_back(0);
        k=ends.size()/2;
        pool=avail.size();
        assert(k>=2&&2*k+pool==q+1);
        if(3*k<=T)pairup(0,(1u<<(2*k))-1);
        return ans;
    }
};
int main(){
    string line;
    while(getline(cin,line)){
        int m,h;uint64_t seed;
        istringstream s(line);
        s>>m>>h>>seed;
        assert(s&&m>=2&&m<=6&&h>=3&&h<=10&&h==__builtin_popcountll(seed)&&!(seed&1));
        assert(m==6||(seed>>(1<<m))==0);
        if(q!=(1<<m)){q=1<<m;memo.clear();}
        vec x=physical().compute(seed,h%2);
        if(h%2){for(auto &v:x)v*=2;}
        else if(3*(h+2)<=2*T){
            vec y=physical().compute(seed,2);
            for(int j=3;j<=T;j++)x[j]+=y[j];
        }
        cout<<m<<" "<<h<<" "<<seed;
        for(int j=3;j<=min(T,2*q+1);j++)cout<<" "<<out(x[j]);
        cout<<endl;
    }
}