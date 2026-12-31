// Fixed-point lower / upper bounds for the middle-insertion contraction.
// Build: g++ -std=c++17 -O3 -fopenmp contract16.cpp -lgmpxx -lgmp -o contract
// Run: ./contract h N K  (K even-moment pairs)
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <vector>
#include <map>
using namespace std;
using Z=mpz_class;
using P=vector<int>;
using Vec=vector<Z>;
struct Step {int src,target; long mult;}; // negative = append
constexpr int bits=416;
const Z scale=Z(1)<<bits;
struct Distinct{
    Vec p;
    map<P,Z> cache;
    Distinct(int h,int K,int sign):p(2*K+1){
        Z c=1;
        for(int i=0;i<=h;i++){
            if((((i+h/2)&1)?-1:1)==sign){
                Z y=c;
                for(int j=1;j<=2*K;j++) {y*=h-2*i; p[j]+=y;}
            }
            c=c*(h-i)/(i+1);
        }
        cache[{}]=1;
    }
    Z eval(const P& a){
        auto it=cache.find(a);
        if(it!=cache.end())return it->second;
        P b=a; int j=b.back();b.pop_back();
        Z v=p[j]*eval(b);
        for(int i=0;i<int(b.size());i++){
            P c=b;
            c[i]+=j; sort(c.begin(),c.end());
            v-=eval(c);
        }
        return cache.emplace(a,v).first->second;
    }
};
int main(int argc,char **argv){
    assert(argc==4);
    int h=stoi(argv[1]),N=stoi(argv[2]),K=stoi(argv[3]);
    assert(2<=h && h%2==0 && h<=18 && N>2*h && N>=(1<<(h-1)) && N<=1000000 && K>=1 && K<=20 && 2*K<=N);
    vector<P> list={{}};
    map<P,int> ids={{{},0}};
    vector<vector<Step>> steps(K+1);
    P start={0,1};
    for(int k=1;k<=K;k++){
        for(int i=start[k-1];i<start[k];i++) {
            P a=list[i];
            auto assign=[&](P p,long mult) {
                int id=int(list.size()); sort(p.begin(),p.end());
                auto t=ids.emplace(p,id);
                if(t.second) list.push_back(p);
                steps[k].push_back({i,t.first->second,mult});
            };
            P b=a;b.push_back(1);
            assign(b,-1);
            for(int j=0;j<int(a.size());){
                b=a;b[j]++;
                int x=j;while(j<int(a.size())&&a[j]==a[x])j++;
                assign(b,j-x);
            }
        }
        start.push_back(list.size());
    }
    int M=list.size();
    // G-lo of all sizes, G-hi only of current size and layer sums.
    vector<Vec> g(N,Vec(M)), sums(N,Vec(K+1));
    Vec upper(M),lo(M),hi(M);
    upper[0]=g[0][0]=scale;
    for(int t=1;t<N;t++) {
        long d=long(t)*(N-t);
        g[t][0]=scale;
        for(int k=1;k<=K;k++){
            for(int j=start[k];j<start[k+1];j++)lo[j]=hi[j]=0;
            for(auto e:steps[k]){
                long c=e.mult<0?t-int(list[e.src].size()):e.mult;
                if(c<=0)continue;
                mpz_addmul_ui(lo[e.target].get_mpz_t(),g[t][e.src].get_mpz_t(),c);
                mpz_addmul_ui(hi[e.target].get_mpz_t(),upper[e.src].get_mpz_t(),c);
            }
            for(int j=start[k];j<start[k+1];j++){
                g[t][j]=g[t-1][j]+lo[j]/d;
                upper[j]+=(hi[j]+d-1)/d;
                sums[t][k]+=upper[j];
            }
        }
    }
    Distinct plus(h,K,1), minus(h,K,-1);
    cout<<"input "<<h<<" "<<N<<" "<<K<<" "<<bits<<"\n";
    for(int k=1;k<=K;k++){
        int l=start[k],w=start[k+1]-l;
        map<P,int> uniq;vector<int> addr(w*w);
        for(int i=0;i<w;i++)for(int j=0;j<w;j++){
            P a=list[l+i];
            for(int u:list[l+j])a.push_back(u);
            sort(a.begin(),a.end());
            addr[i*w+j]=uniq.emplace(a,int(uniq.size())).first->second;
        }
        Vec weight(uniq.size());
        Z excess=0;
        for(int t=1;t<N;t++)
            excess+=(sums[t][k]-sums[t-1][k])*sums[N-t][k];
        // Fold the convolution for N=2m or 2m+1. Keep all weights nonnegative.
        int m=N/2;
        #pragma omp parallel
        {
            Vec local(uniq.size());
            Z z;
            #pragma omp for schedule(static)
            for(int t=1;t<=m;t++){
                for(int i=0;i<w;i++){
                    z=g[N-t][l+i]-g[N-t-1][l+i];
                    z*=2;
                    if(t==m){
                        if(N%2==0) z=0;
                        z+=g[m][l+i];
                    }
                    if(z==0)continue;
                    for(int j=0;j<w;j++)
                        mpz_addmul(local[addr[i*w+j]].get_mpz_t(),z.get_mpz_t(),g[t][l+j].get_mpz_t());
                }
            }
            #pragma omp critical
            for(size_t i=0;i<local.size();i++)weight[i]+=local[i];
        }
        Vec fall(2*k+1);fall[2*k]=1;
        for(int j=2*k;j>0;j--)fall[j-1]=fall[j]*(N-j+1);
        Z val[2]={0,0},bound[2]={0,0};
        for(auto& [a,id]:uniq){
            excess-=weight[id];
            Z f=fall[a.size()];if(k%2)f=-f;
            Z q[2]={f*plus.eval(a),f*minus.eval(a)};
            for(int i:{0,1}){
                val[i]+=weight[id]*q[i];
                Z b=abs(q[i]);if(b>bound[i])bound[i]=b;
            }
        }
        assert(excess>=0);
        Z den=scale*scale*fall[0];
        cout<<2*k<<" "<<den;
        for(int i:{0,1}){
            Z e=bound[i]*excess;assert(e<=val[i]);
            cout<<" "<<val[i]<<" "<<e;
        }
        cout<<endl;
    }
}
