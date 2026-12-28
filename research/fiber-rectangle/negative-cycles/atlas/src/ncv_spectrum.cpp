// Characteristic polynomial of a signed complete graph and of vertex deletions.
// Uses Tr(A^j), j<=13, and the diagonal powers in the cofactor resolvent identity.
// The absolute row sum is n-1. Bounds for the signed integer arithmetic are checked in the paper.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <map>
#include <vector>
using namespace std;
using ll=int64_t;
using P=array<ll,14>;
struct Data {
    P c{},tr{},sq{};
    array<P,13> card{},diag{};
    int n;
    Data(int N,uint64_t code,int last,int b3):n(N) {
        ll A[13][13]{},power[13][13]{},aux[13][13]{};
        for(int i=0;i<n;i++){
            power[i][i]=1;
            for(int j=0;j<i;j++){
                bool neg=false;
                if(j){if(i==12)neg=(last>>j&1);else {neg=code&1;code>>=1;}}
                A[i][j]=A[j][i]=neg?-1:1;
            }
        }
        assert(!code);
        c[0]=1;tr[0]=n;
        for(int i=0;i<n;i++)card[i][0]=diag[i][0]=1;
        for(int j=1;j<=n;j++){
            for(int a=0;a<n;a++)for(int b=a;b<n;b++){
                ll h=0;
                for(int t=0;t<n;t++)h+=A[a][t]*power[t][b];
                aux[a][b]=aux[b][a]=h;
            }
            for(int a=0;a<n;a++){
                for(int b=0;b<n;b++)power[a][b]=aux[a][b];
                tr[j]+=diag[a][j]=power[a][a];
            }
            ll term=0;
            for(int i=1;i<=j;i++)term+=tr[i]*c[j-i];
            assert(term%j==0);
            c[j]=-term/j;
            ll sum=0;
            for(int a=0;a<n;a++){
                for(int i=0;i<=j;i++)card[a][j]+=c[j-i]*diag[a][i];
                sum+=card[a][j];
                if(j<=5)sq[j]+=diag[a][j]*diag[a][j];
            }
            assert(sum==(n-j)*c[j]);
        }
        assert(tr[3]==n*(n-1)*(n-2)-12*b3);
        sort(card.begin(),card.begin()+n);
    }
};
int intersect(const Data& a,const Data& b){
    int i=0,j=0,count=0;
    while(i<a.n&&j<a.n){
        if(a.card[i]<b.card[j])i++;
        else if(b.card[j]<a.card[i])j++;
        else {i++;j++;count++;}
    }
    return count;
}
void run(string root,int n){
    ifstream f(root+"/collisions_"+to_string(n)+(n==12?"_0_110":n==13?"_0_143":"")+".txt");
    assert(f);
    string line;
    ll np=0,ncl=0,ng=0,cl[5]{},pairct[5]{},dis[14]{},ic[14]{},common[14]{};
    ll ex=0;
    while(getline(f,line)){
        if(line.empty())continue;
        istringstream ss(line);int m,b;string s;
        ss>>m;
        if(n<13){ss>>s;assert(s=="NCV");}
        ss>>b;
        for(int j=4;j<=n;j++)ss>>s;
        if(n<13){ss>>s;assert(s=="classes");}
        vector<Data> g;
        for(int i=0;i<m;i++){
            uint64_t v=0;int top=0;ss>>v;
            if(n==13){char q;ss>>q>>top;assert(q==',');}
            assert(ss);g.emplace_back(n,v,top,b);
        }
        assert(!(ss>>s));
        int mult=(n<12||12*b==n*(n-1)*(n-2))?1:2;
        np+=mult*m*(m-1)/2;ncl+=mult*m;ng+=mult;
        int flags[6][5]{};
        for(int i=0;i<m;i++)for(int j=0;j<i;j++){
            auto &x=g[i],&y=g[j];
            int l=0;
            while(l<=n&&x.c[l]==y.c[l])++l;
            if(l>n)l=0;
            assert(!l || l>=6);
            assert((x.sq[3]==y.sq[3])==(x.c[6]==y.c[6]));
            if(x.c[6]!=y.c[6]){
                if(!ex++)cout<<"first split "<<n<<" row "<<ng<<" pair "<<j<<" "<<i<<" Delta(c6) "<<x.c[6]-y.c[6]<<" Delta(sum d3^2) "<<x.sq[3]-y.sq[3]<<"\n";
            }
            dis[l]+=mult;
            int k=intersect(x,y);ic[k]+=mult;
            if(!l)common[k]+=mult;
            bool tests[]={!l,k>0,!l&&k>0,k==n,l==0||l>6};
            for(int a=0;a<5;a++)if(tests[a]){
                flags[i][a]=flags[j][a]=1;pairct[a]+=mult;
            }
        }
        for(int i=0;i<m;i++)for(int a=0;a<5;a++)cl[a]+=flags[i][a]*mult;
    }
    cout<<"n "<<n<<" groups "<<ng<<" classes "<<ncl<<" pairs "<<np<<"\n";
    auto row=[&](const char* name,ll *v,int end){cout<<name;for(int j=0;j<end;j++)cout<<" "<<v[j];cout<<"\n";};
    row("classes-full-card-both-deck-six",cl,5);row("pairs-full-card-both-deck-six",pairct,5);
    row("first-difference",dis,n+1);row("deck-overlap",ic,n+1);row("full-and-overlap",common,n+1);
    cout<<flush;
}
int main(int argc,char** argv){
    for(int n=8;n<=13;n++)run(argc>1?argv[1]:"../results",n);
}