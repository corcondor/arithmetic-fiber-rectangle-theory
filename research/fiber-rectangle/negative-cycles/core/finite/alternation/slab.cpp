// Uniform half-block moment bounds. Positive and negative parts separated.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <iostream>
#include <limits>
#include <string>
using namespace std;
using Z=mpz_class;
using Part=vector<int>;
using Real=Z;
constexpr int BITS=224;
const Z scale=Z(1)<<BITS;
bool upward;
Z divi(const Z& a, unsigned long b){
    if(upward)return (a+b-1)/b;
    return a/b;
}
Z cut(const Z& a, unsigned b=BITS){
    if(upward)return -((-a)>>b);
    return a>>b;
}
#ifndef DEPTH
#define DEPTH 12
#endif
constexpr int R=DEPTH;
struct U {
    Real a[R+1]{};
    void add(const U& b,int w,int den=1){
        for(int i=0;i<=R;i++)a[i]+=divi(w*b.a[i],den);
    }
    void divide(int v){for(auto &x:a)x=divi(x,v);}
    void div1(int j,int m){
        for(int i=1;i<=R;i++)a[i]+=divi(a[i-1]*j,m);
        a[R]=divi(a[R]*m,m-j);
    }
    void times(const U &x,const U &y,const Real& w){
        for(int i=0;i<=R;i++){
            Real v=x.a[i]*w; if(v==0)continue;
            for(int j=0;j<=R;j++)mpz_addmul(a[min(R,i+j)].get_mpz_t(),v.get_mpz_t(),y.a[j].get_mpz_t());
        }
    }
};
struct PairPoly{
    U p[2];
    void mul(const PairPoly &x,const PairPoly &y,const Real& w,int s){
        if(w==0)return;
        for(int b:{0,1})for(int c:{0,1})p[b^c^s].times(x.p[b],y.p[c],w);
    }
};
struct Distinct{
    vector<Z> powq;
    map<Part,Z> cache;
    Distinct(int h,int d,int sign):powq(d+1){
        Z c=1;
        for(int j=0;j<=h;j++){
            if((((j+h/2)&1)?-1:1)==sign){
                Z x=c;
                for(int i=1;i<=d;i++){x*=h-2*j;powq[i]+=x;}
            }
            c=c*(h-j)/(j+1);
        }
        cache[{}]=1;
    }
    Z get(const Part& p){
        auto it=cache.find(p);
        if(it!=cache.end())return it->second;
        Part b=p;int t=b.back();b.pop_back();
        Z z=powq[t]*get(b);
        for(int i=0;i<int(b.size());i++){
            Part u=b;u[i]+=t;sort(u.begin(),u.end());z-=get(u);
        }
        cache[p]=z;return z;
    }
};
struct Data{
    Part v;
    int d;
    Z aut;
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
        elem[b][0].a[0]=scale;
        for(int i=0;i<J;i++){
            elem[b][i+1]=elem[b][i];
            for(int t=1;t<=R;t++)
                elem[b][i+1].a[t]+=divi(elem[b][i].a[t-1]*(2*i+b),base);
        }
    }
    for(int k=0;k<=d;k++){
        for(int id:at[k]){
            auto &a=L[id];
            int l=a.v.size();
            a.c.resize(J-k+1);
            for(int j=0;j<=J-k;j++){
                auto &v=a.c[j];
                if(!k){if(!j)v.a[0]=scale;}
                else{
                    if(j)v.add(a.c[j-1],j+l-1,2);
                    for(auto [i,m]:a.from){
                        v.add(L[i].c[j],m);
                        if((int)L[i].v.size()<l)for(int t=0;t<=R;t++)
                            v.a[min(R,t+1)]+=divi(L[i].c[j+1].a[t]*(2*m*(j+1)),base);
                    }
                    v.divide(j+l);v.div1(j+l,base);
                }
                for(int b=0;b<3;b++){
                    auto &e=elem[b][l+j];
                    for(int r=0;r<=R;r++)for(int s=0;s<=R-r;s++)
                        a.w[b].p[s&1].a[r+s]+=cut(v.a[r]*e.a[s]);
                }
            }
            if(k){
                int m=J-k+1;
                Real tail=cut(scale,m);
                for(int t=1;t<k;t++)tail=divi(tail*(m+t),t);
                tail=divi(tail*(2*(m+1)),m+2-k);
                for(auto& w:a.w)w.p[0].a[R]+=tail;
            }
            for(auto &w:a.w)for(auto &p:w.p)for(auto &z:p.a)z=cut(z,l);
        }
        if(k)for(int id:at[k-1])vector<U>().swap(L[id].c);
    }
}
// On each of two passes use nonnegative operations with directed rounding.
using Row=array<PairPoly,2>;
using Block=vector<Row>;
Block compute(int h,int d,int m,int J,bool up){
    upward=up;
    parts(d);
    half(m,d,J);
    Distinct plus(h,d,1),minus(h,d,-1);
    Block out;
    Z norm=Z(1)<<h;
    for(int i=2;i<=h;i++)norm*=i;
    for(int k=h;k<=d;k+=2){
        for(int single=0;single<=(k==d);single++){
            Block v(k+1);
            for(int u=0;u<=k;u++)for(int i:at[u])for(int j:at[k-u]){
                auto &x=L[i];auto &y=L[j];
                Part p=x.v; p.insert(p.end(),y.v.begin(),y.v.end());
                sort(p.begin(),p.end());
                Z a=plus.get(p),b=minus.get(p);
                Z q=h%4==0?a:b;
                if(single)q=h%4==0?b:a; else if(h%4==0)q-=b;else q-=a;
                if(q==0)continue;
                int s=(u&1)^(q<0);
                Z num=abs(q)*scale, den=norm*x.aut*y.aut;
                Real w=num/den;
                if(up && num%den!=0)w+=1;
                v[p.size()][0].mul(x.w[0],y.w[2],w,s);
                v[p.size()][1].mul(x.w[1],y.w[1],w,s);
            }
            Row res{};
            for(int i=1;i<=k;i++)for(int b=0;b<2;b++)
                for(int l=0;l<2;l++){
                    auto &w=v[i][b].p[l];
                    for(auto &a:w.a)a=cut(a,2*BITS);
                    for(int r=1;r<i;r++)w.div1(r,m);
                    res[b].p[l].add(w,1);
                }
            out.push_back(res);
        }
        norm=norm*m*m;
    }
    
    return out;
}

int main(int argc,char**argv){
    assert(argc==5);
    int h=atoi(argv[1]),d=atoi(argv[2]),m=atoi(argv[3]),J=atoi(argv[4]);
    assert(h>=6&&h%2==0&&d>=h&&d%2==0&&J>=2*d&&2*J<=m);
    auto lo=compute(h,d,m,J,false);
    auto hi=compute(h,d,m,J,true);
    
    printf("%d %d %d %d %d %d\n",h,d,m,J,R,BITS);
    for(int b=0;b<2;b++)for(int i=0;i<(int)lo.size();i++){
        for(int j=0;j<=R;j++)for(int k=0;k<2;k++){
            auto a=lo[i][b].p[k].a[j],z=hi[i][b].p[k].a[j];
            assert(0<=a&&a<=z);
            cout<<a<<" "<<z<<" ";
        }
        puts("");
    }
}

