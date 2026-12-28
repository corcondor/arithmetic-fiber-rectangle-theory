// Independent nonnegative path counts for all surviving card extensions.
// g++ -O3 -std=c++17 -fopenmp check_cards.cpp -o check_cards
// ./check_cards candidates.txt 3
#include <algorithm>
#include <array>
#include <vector>
#include <cassert>
#include <string>
#include <iostream>
#include <sstream>
#include <fstream>
#include <map>
#include <cstdint>
#include <utility>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using namespace std;
using U=uint64_t;
using I=int64_t;
using Key=array<I,15>;
using Deck=array<Key,14>;
struct Code{U lo; int hi,star;};
struct Row{int n,pos;Code a,b;};
struct Test{
    int n;
    int bit[14][14]{};
    int d[14]{};
    array<int,14> c[14]{};
    Test(int n,Code v):n(n){
        int k=0;
        for(int j=2;j<n-1;j++)for(int i=1;i<j;i++)
            bit[i][j]=bit[j][i]=(j==12?(v.hi>>i):(v.lo>>(k++)))&1;
        for(int i=0;i<n-1;i++)bit[i][n-1]=bit[n-1][i]=(v.star>>i)&1;
        assert((v.lo>>k)==0&&v.hi>=0&&v.star>=0&&v.hi<4096&&v.star<(1<<(n-1)));
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++)
            if(neg(i,j,l)){
                ++d[i];++d[j];++d[l];
                c[i][j]++;c[i][l]++;c[j][i]++;c[j][l]++;c[l][i]++;c[l][j]++;
            }
        for(int i=0;i<n;i++)sort(c[i].begin(),c[i].end());
    }
    int neg(int i,int j,int k)const{return bit[i][j]^bit[i][k]^bit[j][k];}
    using Short=array<array<int,4>,14>;
    Short shortkey()const{
        int S[14][14]{},A[14][14]{},B[14][14]{};
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)S[i][j]=1-2*bit[i][j];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            for(int k=0;k<n;k++)A[i][j]+=S[i][k]*S[k][j];
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            for(int k=0;k<n;k++)B[i][j]+=S[i][k]*A[k][j];
        int R[14]{},T[14]{},F[14]{},Rsum=0,Tsum=0;
        int e=n-1,g=n-2;
        for(int i=0;i<n;i++){
            R[i]=B[i][i];Rsum+=R[i];
            for(int j=0;j<n;j++)F[i]+=A[i][j]*A[i][j];
            T[i]=F[i]-(2*n-3)*e;Tsum+=T[i];
        }
        Short answer{};
        for(int i=0;i<n;i++){
            int p=0,q=0,z=0;
            for(int j=0;j<n;j++){
                p+=A[i][j]*B[i][j];
                q+=B[i][j]*B[i][j];
                z+=S[i][j]*A[i][j]*R[j];
            }
            p-=(4*n-10)*R[i]+Rsum;
            int nb=q-(5*n-9)*F[i]+(6*n-9)*g*e-e*g*g;
            int cnt=nb-(Tsum-3*T[i])-(R[i]*R[i]+2*z-9*(F[i]-e*e)+4*e*g);
            int v3=e*g-R[i],v4=e*g*(n-3)-T[i],v5=e*g*(n-3)*(n-4)-p;
            int v6=e*g*(n-3)*(n-4)*(n-5)-cnt;
            assert(v3==4*d[i]&&((v4|v5|v6)&3)==0&&v6>=0);
            answer[i]={v3/4,v4/4,v5/4,v6/4};
        }
        sort(answer.begin(),answer.begin()+n);
        return answer;
    }
    void audit(const Deck& d,const Short& s)const{
        for(int i=0;i<n;i++)for(int j=3;j<=6;j++)assert(d[i][j]==s[i][j-3]);
    }
    bool iso(const Test& b)const{
        if(n!=b.n)return false;
        int dom[14]{},order[14]{},image[14]{};
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++)if(c[i]==b.c[j])dom[i]|=1<<j;
            if(!dom[i])return false;
            order[i]=i;
        }
        sort(order,order+n,[&](int i,int j){return __builtin_popcount(dom[i])<__builtin_popcount(dom[j]);});
        auto dfs=[&](auto&& self,int t,int avail)->bool{
            if(t==n)return true;
            int i=order[t];
            for(int v=avail&dom[i];v;v&=v-1){
                int j=__builtin_ctz(v);image[i]=j;
                bool match=true;
                for(int r=1;r<t;r++)if(neg(order[0],i,order[r])!=b.neg(image[order[0]],j,image[order[r]])){match=false;break;}
                if(match&&self(self,t+1,avail^(1<<j)))return true;
            }
            return false;
        };
        return dfs(dfs,0,(1<<n)-1);
    }
    pair<Key,Deck> evaluate()const{
        Deck hits{};Key sums{};
        I fac[14]={1};for(int i=1;i<14;i++)fac[i]=fac[i-1]*i;
        vector<array<I,13>> partial(1<<(n-1));
        for(int r=2;r<n;r++){
            int signs[13][13];
            for(int i=0;i<r;i++)for(int j=0;j<r;j++)signs[i][j]=neg(i,j,r);
            for(int mask=1;mask<1<<r;mask++){
                int L=__builtin_popcount(mask)+1;
                if(L==2){partial[mask][__builtin_ctz(mask)]=0;continue;}
                I temp=0;
                for(int ends=mask;ends;ends&=ends-1){
                    int u=__builtin_ctz(ends),sub=mask^(1<<u);
                    I path=0;
                    for(int prem=sub;prem;prem&=prem-1){
                        int v=__builtin_ctz(prem);
                        I x=partial[sub][v];
                        path+=signs[u][v]?fac[L-3]-x:x;
                    }
                    partial[mask][u]=path;temp+=path;
                }
                assert(temp%2==0);
                I add=temp/2;
                sums[L]+=add;hits[r][L]+=add;
                for(int u=mask;u;u&=u-1)hits[__builtin_ctz(u)][L]+=add;
            }
        }
        for(int i=0;i<n;i++)assert(hits[i][3]==d[i]);
        sort(hits.begin(),hits.begin()+n);
        return {sums,hits};
    }
};

struct Outcome{int cut=0;int typ=0;};
Outcome examine(Row r,bool insist){
    Test u(r.n,r.a),v(r.n,r.b);
    auto s=u.shortkey(),t=v.shortkey();
    for(int i=0;i<r.n;i++)for(int j=0;j<3;j++)assert(s[i][j]==t[i][j]);
    if(s!=t&&!insist)return {6,0};
    if(s==t&&u.iso(v))return {0,1};
    auto x=u.evaluate(),y=v.evaluate();
    u.audit(x.second,s);v.audit(y.second,t);
    int k=r.n+1;
    for(int i=0;i<r.n;i++)for(int j=3;j<k;j++)if(x.second[i][j]!=y.second[i][j])k=j;
    assert((k>6)==(s==t)&&k>=6);
    if(k>r.n)assert(x.first==y.first);
    return {k,k>r.n?2:0};
}
#ifndef NCV_CARDS_LIBRARY
int main(int argc,char**argv){
    assert(argc==3||argc==4);
    int th=stoi(argv[2]);
    assert(th>=1&&th<=32);
    ifstream f(argv[1]);assert(f);
    string line;
    map<int,I> freq;
    I seen=0;
    int n=0;
    constexpr int batch=4096;
    int round=0;
    while(f){
        vector<Row> data;
        data.reserve(batch);
        while(int(data.size())<batch&&getline(f,line)){
            if(line.empty())continue;
            istringstream s(line);
            Row r{};s>>r.n>>r.pos>>r.a.lo>>r.a.hi>>r.a.star>>r.b.lo>>r.b.hi>>r.b.star;
            assert(s&&r.n>=12&&r.n<=14&&(!n||n==r.n));
            string ex;assert(!(s>>ex));n=r.n;
            data.push_back(r);
        }
        int num=int(data.size());
        if(!num)break;
        vector<Outcome> values(num);
        #pragma omp parallel for num_threads(th) schedule(dynamic,8)
        for(int j=0;j<num;j++)values[j]=examine(data[j],argc==4||j==0);
        for(int j=0;j<num;j++){
            auto [k,t]=values[j];
            auto r=data[j];
            if(t==2||!freq.count(k)){
                cout<<"example "<<k<<" "<<r.n<<" "<<r.pos<<" "<<r.a.lo<<" "<<r.a.hi<<" "<<r.a.star<<" "
                    <<r.b.lo<<" "<<r.b.hi<<" "<<r.b.star<<endl;
            }
            freq[k]++;
        }
        seen+=num;
        if((++round%32)==0)cout<<"checked "<<seen<<endl;
    }
    assert(f.eof());
    cout<<"total "<<seen<<" n "<<n<<endl;
    for(auto [cut,num]:freq)cout<<"first "<<cut<<" number "<<num<<endl;
    cout<<"PASS"<<endl;
}

#endif
