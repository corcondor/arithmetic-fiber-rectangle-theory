// Negative cycle vectors after deleting a vertex, using A/B slots.
// g++ -O3 -std=c++17 blocks17.cpp -o blocks17
// ./blocks17                 (the 17-vertex example and a finite search)
// ./blocks17 example         (just the example)
#include "switch.hpp"
#include <cassert>
#include <tuple>
#include <sstream>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
constexpr int LIM=17;
using Rec=array<I,LIM+1>;
using Local=array<Rec,LIM>;
struct Expanded{
    int n=0,a[LIM]{};
    int tri(int i,int j,int k)const{return ((a[i]>>j)^(a[i]>>k)^(a[j]>>k))&1;}
    int c(int i,int j)const{
        int q=pc(a[i]^a[j]);return a[i]>>j&1?n-q:q;
    }
    int saturated()const{
        int m=0;for(int i=0;i<n;i++)for(int j=0;j<i;j++)m+=c(i,j)==n-2;
        return m;
    }
    void edge(int x,int y){
        assert(x!=y&&!(a[x]>>y&1));
        a[x]|=1<<y;a[y]|=1<<x;
    }
    template<int K> Expanded(const Graph<K>& g,int slots,int types){
        assert((types&~slots)==0);
        n=K+3*pc(slots);assert(n<=LIM);
        int start[K+1];start[0]=0;
        for(int i=0;i<K;i++){
            int u=start[i];start[i+1]=u+1+3*(slots>>i&1);
            if(slots>>i&1)for(int j=0;j<4;j++)for(int k=0;k<j;k++)
                if((k>0)==bool(types>>i&1))edge(u+k,u+j);
            for(int j=0;j<i;j++)if(g.a[i]>>j&1)
                for(int x=u;x<start[i+1];x++)for(int y=start[j];y<start[j+1];y++)edge(x,y);
        }
    }
    Expanded(const Expanded& g,int del){
        n=g.n-1;
        for(int i=0;i<g.n;i++)if(i!=del)
            for(int j=0;j<i;j++)if(j!=del&&(g.a[i]>>j&1))edge(i-(i>del),j-(j>del));
    }
    // Signed rather than negative path counts. Each cycle is rooted at
    // its largest vertex, and both orientations contribute to S.
    pair<Rec,Local> evaluate()const{
        vector<array<I,LIM-1>> paths(1<<(n-1));
        I fac[LIM]={1};for(int i=1;i<n;i++)fac[i]=fac[i-1]*i;
        Rec total{};Local at{};
        for(int v=2;v<n;v++){
            for(int b=1;b<(1<<v);b++){
                int k=pc(b)+1;
                I S=0;
                for(int z=b;z;z&=z-1){
                    int i=low(z),m=b^(1<<i);
                    I value=0;
                    if(m==0)value=1-2*(a[v]>>i&1);
                    for(int y=m;y;y&=y-1){
                        int j=low(y);
                        value+=paths[m][j]*(1-2*(a[i]>>j&1));
                    }
                    paths[b][i]=value;S+=value*(1-2*(a[v]>>i&1));
                }
                if(k<3)continue;
                assert((fac[k-1]-S)%4==0&&fac[k-1]>=S);
                I neg=(fac[k-1]-S)/4;
                total[k]+=neg;at[v][k]+=neg;
                for(int z=b;z;z&=z-1)at[low(z)][k]+=neg;
            }
        }
        for(int k=3;k<=n;k++){
            I sum=0;for(int i=0;i<n;i++)sum+=at[i][k];
            assert(sum==k*total[k]);
        }
        return {total,at};
    }
    Local audit()const{
        auto p=evaluate();Local d{};
        for(int i=0;i<n;i++){
            Expanded h(*this,i);
            d[i]=h.evaluate().first;
            for(int k=3;k<=n;k++)assert(d[i][k]+p.second[i][k]==p.first[k]);
        }
        sort(d.begin(),d.begin()+n);
        return d;
    }
    // An exhaustive test on the expanded graph, using two-graph equivalence.
    bool iso(const Expanded& h)const{
        assert(n==h.n);
        int v[LIM]{},p[LIM]{},D[LIM];
        auto f=[&](const Expanded& g,int i){
            U x=0;for(int j=0;j<n;j++)if(i!=j)x+=U(1)<<(4*g.c(i,j));
            return x;
        };
        for(int i=0;i<n;i++){
            p[i]=i;int z=0;
            for(int j=0;j<n;j++)z|=(f(*this,i)==f(h,j))<<j;
            if(!z)return false;
            D[i]=z;
        }
        sort(p,p+n,[&](int i,int j){return pc(D[i])<pc(D[j]);});
        auto dfs=[&](auto&& self,int t,int rem)->bool{
            if(t==n)return true;
            int i=p[t];
            for(int z=rem&D[i];z;z&=z-1){
                int j=low(z);v[i]=j;
                int k=1;
                for(;k<t;k++)if(tri(p[0],p[k],i)!=h.tri(v[p[0]],v[p[k]],j))break;
                if(k>=t&&self(self,t+1,rem^(1<<j)))return true;
            }
            return false;
        };
        return dfs(dfs,0,(1<<n)-1);
    }
    using Quick=array<array<int,3>,LIM>;
    Quick basic()const{
        // Rows sum over all partners. The third field is the local
        // signed fifth power of the Seidel matrix.
        int A[LIM][LIM]{};
        Quick z{};
        for(int i=0;i<n;i++){
            A[i][i]=n-1;
            for(int j=0;j<i;j++){
                int b=c(i,j);
                A[i][j]=A[j][i]=(1-2*((a[i]>>j)&1))*(n-2-2*b);
                z[i][0]+=b;z[j][0]+=b;
                z[i][1]+=b*b;z[j][1]+=b*b;
            }
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<j;k++)
            z[i][2]+=A[i][j]*A[i][k]*(1-2*((a[j]>>k)&1));
        sort(z.begin(),z.begin()+n);
        return z;
    }
};
void put(const Rec& r,int n){
    for(int k=3;k<=n;k++)cout<<" "<<r[k];
    cout<<endl;
}
void example(){
    Graph<5> q(0);q.a[1]=4;q.a[2]=2;q.a[3]=16;q.a[4]=8;
    Expanded g(q,30,6),h(q,30,10);
    assert(!g.iso(h)&&g.basic()==h.basic());
    assert(g.saturated()==7&&h.saturated()==6);
    auto a=g.evaluate(),b=h.evaluate();assert(a.first==b.first);
    auto d=g.audit();assert(d==h.audit());
    cout<<"K17 edge saturation "<<g.saturated()<<" "<<h.saturated()<<" NCV";
    put(a.first,17);
    for(int i=0;i<17;){
        int j=i+1;while(j<17&&d[j]==d[i])j++;
        cout<<"card weight "<<j-i;put(d[i],16);i=j;
    }
    cout<<"PASS example"<<endl;
}
template<int K,int B>
void search(){
    U trials=0,next=0,non=0,full=0;
    vector<U> par=parents(K);
    for(U q:par){
        Graph<K> base(q);
        for(int S=1;S<1<<K;S++)if(pc(S)==B){
            for(int U1=S;U1;U1=(U1-1)&S)for(int U2=(U1-1)&S;U2;U2=(U2-1)&S){
                if(pc(U1)!=pc(U2))continue;
                trials++;
                if constexpr(B==2){
                    // The two triangle-degree multisets differ unless
                    // the two quotient slots have equal triangle degrees.
                    if(base.d[low(U1)]!=base.d[low(U2)])continue;
                }
                Expanded g(base,S,U1),h(base,S,U2);
                if(g.basic()!=h.basic())continue;
                next++;
                if(g.iso(h))continue;
                non++;
                auto a=g.evaluate(),b=h.evaluate();assert(a.first==b.first);
                sort(a.second.begin(),a.second.end());sort(b.second.begin(),b.second.end());
                if(a.second!=b.second)continue;
                full++;
                assert(g.audit()==h.audit());
                cout<<"witness "<<g.n<<" "<<q<<" "<<S<<" "<<U1<<" "<<U2<<endl;
            }
        }
    }
    cout<<"n "<<K+3*B<<" slots "<<B<<" bases "<<par.size()<<" tests "<<trials
        <<" through5 "<<next<<" noniso "<<non<<" equal "<<full<<endl;
}
int main(int argc,char**argv){
    example();
    if(argc>1){assert(argc==2&&string(argv[1])=="example");return 0;}
    search<6,3>();search<7,3>();search<4,4>();search<9,2>();search<10,2>();
    cout<<"PASS search"<<endl;
}
