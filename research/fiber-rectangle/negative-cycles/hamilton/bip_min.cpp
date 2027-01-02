// Signed bicliques, sharp minima. Audit via ordered path sums starting
// at the least row in each cycle. Column-pattern reductions are optional.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Use assertions.
#endif
using I=long long;
const int maxR=8;
const int maxS=9;
int r,s,z[maxR]{};
int d(int v){return __builtin_popcount(unsigned(v));}
int dist(int a,int b){int u=d(a^b);return min(u,s-u);}
I fall(int a,int k){I y=1;for(int i=0;i<k;i++)y*=a-i;return y;}
struct Bound{
    I m=1LL<<60,ct=0,other=0;
    vector<int> ex;
} ans[maxR+1];
// Precompute the transitions between possible visited sets. A state at
// (mask,v) counts walks from the least row of mask to v. A row with no
// predecessor starts a fresh walk and is never added at a later step.
struct Step {int to,from,i,j,close;};
vector<Step> tr;
vector<I> dp;
int id(int mask,int v){return (r+s)*mask+v;}
void prepare(){
    tr.clear();dp.assign((1<<(r+s))*(r+s),0);
    for(int i=0;i<r;i++)dp[id(1<<i,i)]=1;
    int rb=(1<<r)-1;
    for(int mask=1;mask<(1<<(r+s));mask++){
        int rows=mask&rb,cols=mask>>r,k=d(rows),m=d(cols);
        if(!k||(k!=m&&k!=m+1))continue;
        int lo=__builtin_ctz(rows);
        if(k==m){
            for(int j=0;j<s;j++)if(cols>>j&1){
                int at=id(mask,r+j);
                if(k>=2)tr.push_back({-1,at,lo,j,k});
                for(int i=lo+1;i<r;i++)if(!(rows>>i&1)){
                    tr.push_back({id(mask|(1<<i),i),at,i,j,0});
                }
            }
        }else{
            for(int i=0;i<r;i++)if((rows>>i&1)&&(i!=lo||m==0)){
                int at=id(mask,i);
                for(int j=0;j<s;j++)if(!(cols>>j&1))tr.push_back({id(mask|(1<<(j+r)),j+r),at,i,j,0});
            }
        }
    }
}
I hosts=0;
void count_cycles(){
    ++hosts;
    // A common sign for all rows after normalization is balanced.
    bool mixed=false,one=false;
    for(int i=1;i<r;i++)mixed|=dist(z[0],z[i])>0;
    if(!mixed)return;
    // A single changed cell, allowing row and column switches.
    for(int a=0;a<r;a++){
        int cost=0;
        for(int i=0;i<r;i++)cost+=dist(z[i],z[a]);
        if(cost==1)one=true;
    }
    // Reuse visited-set memory. Every state used by a transition is written
    // to before reading, so for the tiny starts it suffices to clear every time.
    fill(dp.begin(),dp.end(),0);
    int sign[maxR][maxS];
    for(int i=0;i<r;i++){
        dp[id(1<<i,i)]=1;
        for(int j=0;j<s;j++)sign[i][j]=1-2*((z[i]>>j)&1);
    }
    I sum[maxR+1]={};
    for(auto u:tr){
        I value=dp[u.from]*sign[u.i][u.j];
        if(!u.close)dp[u.to]+=value;
        else sum[u.close]+=value;
    }
    for(int k=2;k<=r;k++){
        I N=fall(r,k)*fall(s,k)/(2*k);
        I value=(2*N-abs(sum[k]))/4;
        assert((2*N-abs(sum[k]))%4==0&&value>=0);
        if(one)assert(value==min(2*k*N/(r*s),N-2*k*N/(r*s)));
        Bound &a=ans[k];
        if(value<a.m)a=Bound{};
        if(value<=a.m){
            a.m=value;a.ct++;
            if(!one)a.other++;
            if(a.ex.empty()||(!one&&a.other==1))a.ex=vector<int>(z,z+r);
        }
    }
}
// Switch columns to make the first row zero. Switch each row to weight
// <=s/2. Choose an order of rows by weight, then lexicographic order.
// Among all column permutations and tie permutations in a weight class,
// minimize the row-major binary word. Each column prefix is then sorted.
// The least significant bit is the leftmost column. The order compares lexval values.
int lexval(int x){int w=0;for(int j=0;j<s;j++)w=2*w+((x>>j)&1);return w;}
vector<int> words;
void rows(int i,int prev,int boundaries){
    if(i==r){count_cycles();return;}
    for(int k=prev;k<int(words.size());k++){
        int v=words[k];
        // No descent in any group of columns whose earlier bits are equal.
        if((v&~(v>>1))&~boundaries&((1<<(s-1))-1))continue;
        if(s==8&&r>=7){
            // Omissions were proved strictly above the target by the row
            // transposition inequality, unless all row distances are 0 or 4
            // or this is a star. Include all rows with pair distances 0,1,4.
            bool ok=true;
            for(int j=0;j<i;j++){int t=dist(z[j],v);if(t==2||t==3)ok=false;}
            if(!ok)continue;
        }
        z[i]=v;
        rows(i+1,k,boundaries|(v^(v>>1)));
    }
}
int main(){
    for(s=3;s<=9;s++)for(r=2;r<=min(s,8);r++){
        if(s==9&&r>=5)continue;
        if(s==8&&r==6)continue;
        hosts=0;words.clear();
        for(auto &a:ans)a=Bound{};
        for(int t=0;t<(1<<s);t++)if(2*d(t)<=s)words.push_back(t);
        sort(words.begin(),words.end(),[](int a,int b){return d(a)==d(b)?lexval(a)<lexval(b):d(a)<d(b);});
        prepare();rows(1,0,0);
        cout<<r<<"x"<<s<<" sorted patterns="<<hosts<<" transitions="<<tr.size()<<endl;
        for(int k=2;k<=r;k++){
            I N=fall(r,k)*fall(s,k)/(2*k),unit=2*k*N/(r*s);
            auto &a=ans[k];cout<<"  length "<<2*k<<" minority "<<a.m<<" edge "<<unit;
            if(a.other){cout<<" other "<<a.other<<" example";for(int x:a.ex)cout<<" "<<x;}
            if(!a.m)cout<<" monochrome";
            cout<<endl;
        }
    }
    cout<<"DONE\n";
}
