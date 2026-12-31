// Uniform half-block moment bounds. Positive and negative parts separated.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <limits>
#include <string>
using namespace std;
using Z=mpz_class;
using Part=vector<int>;
#include "dyadic.hpp"
#include <iostream>
#include <cstdint>
#ifndef DEPTH
#define DEPTH 12
#endif
constexpr int R=DEPTH;
struct U {
    Real a[R+1]{};
    void add(const U& b,Real w){
        for(int i=0;i<=R;i++)a[i]+=w*b.a[i];
    }
    void divide(int v){for(auto &x:a)x/=v;}
    void div1(int j,int m){
        for(int i=1;i<=R;i++)a[i]+=a[i-1]*j/m;
        a[R]=a[R]*m/(m-j);
    }
    void times(const U &x,const U &y,Real w){
        for(int i=0;i<=R;i++){
            Real v=x.a[i]*w;
            for(int j=0;j<=R-i;j++)a[i+j]+=v*y.a[j];
            for(int j=R-i+1;j<=R;j++)a[R]+=v*y.a[j];
        }
    }
};
struct PairPoly{
    U p[2];
    void mul(const PairPoly &x,const PairPoly &y,Real w,int s){
        if(!w.n)return;
        for(int b:{0,1})for(int c:{0,1})p[b^c^s].times(x.p[b],y.p[c],w);
    }
};
struct Data{
    Part v;
    int d;
    Z aut;
    vector<pair<int,int>> edge;
    vector<pair<int,int>> from;
    vector<U> c;
    PairPoly w[3];
};
vector<Data> L;
map<Part,int> ids;
vector<vector<int>> at;
void parts(int d){
    L.clear();ids.clear();at.clear();at.resize(d+1);
    L.push_back({{},0,1});at[0]={0};ids[{}]=0;
    for(int k=1;k<=d;k++)for(auto id:at[k-1]){
        for(int j=-1;j<(int)L[id].v.size();j++){
            auto p=L[id].v;
            if(j<0)p.push_back(1); else p[j]++;
            sort(p.begin(),p.end());
            if(ids.count(p))continue;
            int i=int(L.size());at[k].push_back(i);ids[p]=i;
            Data b{p,k,1};
            for(int l=0,m=0;l<(int)p.size();l=m){
                m=l+1;while(m<(int)p.size()&&p[m]==p[l])m++;
                Part a=p;
                if(p[l]==1)a.erase(a.begin());else a[l]--;
                b.from.emplace_back(ids.at(a),m-l);
                for(int t=2;t<=m-l;t++)b.aut*=t;
            }
            L.push_back(b);
        }
    }
}

void half(int base,int d,int J){
    vector<U> elem[3];
    for(int b=0;b<3;b++){
        elem[b].resize(J+1);
        elem[b][0].a[0]=1;
        for(int i=0;i<J;i++){
            elem[b][i+1]=elem[b][i];
            for(int t=1;t<=R;t++)
                elem[b][i+1].a[t]+=elem[b][i].a[t-1]*(2*i+b)/base;
        }
    }
    for(int k=0;k<=d;k++){
        for(int id:at[k]){
            auto &a=L[id];
            int l=a.v.size();
            a.c.resize(J-k+1);
            for(int j=0;j<=J-k;j++){
                auto &v=a.c[j];
                if(!k){if(!j)v.a[0]=1;}
                else{
                    if(j)v.add(a.c[j-1],Real(j+l-1).shift(-1));
                    for(auto [i,m]:a.from){
                        v.add(L[i].c[j],m);
                        if((int)L[i].v.size()<l)for(int t=0;t<=R;t++)
                            v.a[min(R,t+1)]+=L[i].c[j+1].a[t]*(2*m*(j+1))/base;
                    }
                    v.divide(j+l);v.div1(j+l,base);
                }
                for(int b=0;b<3;b++){
                    auto &e=elem[b][l+j];
                    for(int r=0;r<=R;r++)for(int s=0;s<=R-r;s++)
                        a.w[b].p[s&1].a[r+s]+=v.a[r]*e.a[s];
                }
            }
            if(k){
                int m=J-k+1;
                Real tail=Real(1).shift(-m);
                for(int t=1;t<k;t++)tail=tail*(m+t)/t;
                tail=tail*(2*(m+1))/(m+2-k);
                for(auto& w:a.w)w.p[0].a[R]+=tail;
            }
            for(auto &w:a.w)for(auto &p:w.p)for(auto &z:p.a)z=z.shift(-l);
        }
        if(k)for(int id:at[k-1])vector<U>().swap(L[id].c);
    }
}

using Count=__uint128_t;
struct Edge{int i,j,to,sg;Real w[2];};
struct Scatter{int i,j,sg;Real w[2];};
vector<Edge> cross;
vector<Scatter> scatter;
vector<int> targets;
vector<vector<pair<int,Count>>> cache;
vector<char> done;
void transform(int id){
    if(done[id])return;
    done[id]=1;
    if(!id){cache[id]={{0,1}};return;}
    auto p=L[id].v;int t=p.back();p.pop_back();
    map<int,Count> x;
    if(t>=2){
        int b=ids.at(p);transform(b);
        for(auto [i,n]:cache[b]){
            auto u=L[i].v;u.push_back(t);sort(u.begin(),u.end());
            x[ids.at(u)]+=n;
        }
    }
    for(int j=0;j<(int)p.size();j++){
        auto u=p;u[j]+=t;sort(u.begin(),u.end());
        int b=ids.at(u);transform(b);
        for(auto [i,n]:cache[b])x[i]+=n;
    }
    cache[id].assign(x.begin(),x.end());
}
void pre(int d){
    parts(d);
    cache.resize(L.size());done.resize(L.size());
    for(int k=1;k<=d;k++)for(int i:at[k-1]){
        auto p=L[i].v;
        Part b=p;b.push_back(1);sort(b.begin(),b.end());
        L[ids.at(b)].edge.emplace_back(i,-1);
        for(int j=0;j<(int)p.size();){
            Part u=p;u[j]++;sort(u.begin(),u.end());
            int l=j;while(j<(int)p.size()&&p[j]==p[l])j++;
            L[ids.at(u)].edge.emplace_back(i,j-l);
        }
    }
    for(int k=6;k<=d;k+=2){
        for(auto id:at[k]){
            if(L[id].v[0]>=2)targets.push_back(id);
            transform(id);
            for(auto [i,c]:cache[id]){
                int s=(L[id].v.size()-L[i].v.size())&1;
                Z z;mpz_import(z.get_mpz_t(),1,1,sizeof(c),0,0,&c);
                
                scatter.push_back({id,i,s,{Real::fromZ(z,0,false),Real::fromZ(z,0,true)}});
            }
        }
        for(int a=0;a<=k;a++)for(auto i:at[a])for(auto j:at[k-a]){
            auto p=L[i].v;
            for(auto u:L[j].v)p.push_back(u);
            sort(p.begin(),p.end());
            Z den=L[i].aut*L[j].aut;
            cross.push_back({i,j,ids.at(p),a&1,{Real::frac(1,den,false),Real::frac(1,den,true)}});
        }
    }
    cache.clear();cache.shrink_to_fit();
}
void point(int N,int d){
    int t=N/2;
    vector<Real> g(L.size());g[0]=1;
    for(int r=1;r<=t;r++){
        for(int j=1;j<(int)L.size();j++){
            int l=L[j].v.size();if(l>r)continue;
            Real x=0;
            for(auto [i,m]:L[j].edge)x+=g[i]*(m<0?r-l+1:N*m);
            g[j]+=x/(r*(N-r));
        }
        if(r==t||(N%2==0&&r+1==t)){
            for(int j=0;j<(int)L.size();j++){
                Real a=Real::fromZ(L[j].aut,0,upper);
                int s=(r==t)?0:2;
                L[j].w[s].p[0].a[0]=g[j]*a;
            }
        }
    }
}
using Row=vector<PairPoly>;
Row run(int m,int d,int J,int up,int b){
    upper=up;
    for(auto &i:L){i.c.clear();for(auto &w:i.w)w={};}
    if(J)half(m,d,J);else point(m,d);
    Row a(L.size()),v(L.size());
    for(auto &e:cross){
        if(J) {
            // Odd and even N are treated separately by main.
            a[e.to].mul(L[e.i].w[b],L[e.j].w[2-b],e.w[up],e.sg);
        }else a[e.to].p[e.sg].a[0]+=L[e.i].w[0].p[0].a[0]*L[e.j].w[(m&1)?0:2].p[0].a[0]*e.w[up];
    }
    for(int j=1;j<(int)L.size();j++){
        for(int r=1;r<(int)L[j].v.size();r++)for(auto& p:a[j].p){
            if(J)p.div1(r,m);else p.a[0]=p.a[0]*m/(m-r);
        }
    }
    for(auto&e:scatter)for(int b=0;b<=1;b++){
        if(J)v[e.j].p[b^e.sg].add(a[e.i].p[b],e.w[up]);
        else v[e.j].p[b^e.sg].a[0]+=a[e.i].p[b].a[0]*e.w[up];
    }
    return v;
}


int main(int argc,char**argv){
    assert(argc==5&&sizeof(long)==8);
    int m=atoi(argv[1]),n=atoi(argv[2]),d=atoi(argv[3]),J=atoi(argv[4]);
    assert(d<=34&&d%2==0&&m>=d&&((!J&&R==0)||(J>=2*d&&2*J<=m&&R>0)));
    pre(d);
    for(int N=m;N<=n;N++)for(int b=0;b<=int(J>0);b++){
        auto x=run(N,d,J,0,b),y=run(N,d,J,1,b);
        printf("N %d %d %d %d %d\n",N,d,J,b,R);
        for(int j:targets){
            Z q[2]{};
            for(int k=0;k<2;k++){
                auto &r=x[j].p[k];auto &s=y[j].p[1-k];
                for(int i=0;i<=R;i++)assert(r.a[i].fixed(false)<=y[j].p[k].a[i].fixed(true));
                Z v=s.a[0].fixed(true)-r.a[0].fixed(false);
                for(int i=1;i<R;i++){Z a=s.a[i].fixed(true)-r.a[i].fixed(false);if(a>0)v+=a;}
                if(R)v+=y[j].p[0].a[R].fixed(true)+y[j].p[1].a[R].fixed(true);
                q[k]=v;
            }
            for(int p:L[j].v)printf("%d,",p);
            assert(-q[0]<=q[1]);
            cout<<" "<<-q[0]<<" "<<q[1]<<"\n";
        }
    }
}

