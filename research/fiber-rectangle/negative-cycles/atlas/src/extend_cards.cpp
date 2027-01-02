// Enumerate all extensions of two different orders n-1 switching classes
// with the same full negative cycle vector. Keep only pairs with equal
// multisets of vertex counts through length five. Do not suppress twins.
// g++ -std=c++17 -O3 -march=native -fopenmp extend_cards.cpp -o extend_cards
// ./extend_cards 14 results/collisions_13_0_143.txt candidates.txt 3
#include <array>
#include <cassert>
#include <algorithm>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cstdint>
#include <utility>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
using U=uint64_t;
struct Code{U a;int b;};
struct Task{Code g,h;int line,b3,b4;};
static U salt[128];
U mix64(U t){
    t*=0xde5fb9d2630458e9ULL;
    t^=t>>27;t*=0xef443d2305baab5fULL;
    return t^(t>>33);
}
inline int pc(int t){return __builtin_popcount(unsigned(t));}
template<int M>
struct Graph{
    int r[M]{},d[M]{};
    Graph()=default;
    Graph(Code code,int b){
        int k=0;
        for(int j=2;j<M;j++)for(int i=1;i<j;i++){
            int x=(j==12?(code.b>>i):(code.a>>(k++)))&1;
            r[i]|=x<<j;r[j]|=x<<i;
        }
        assert((code.a>>k)==0&&code.b>=0&&code.b<4096&&(code.b&1)==0);
        init(b);
    }
    int sign(int i,int j)const{return 1-2*((r[i]>>j)&1);}
    int count(int i,int j)const{
        int z=pc(r[i]^r[j]);return sign(i,j)>0?z:M-z;
    }
    void init(int b){
        int sum=0;
        for(int i=0;i<M;i++){
            int s=0;
            for(int j=0;j<M;j++)s+=count(i,j);
            assert(s%2==0);d[i]=s/2;sum+=d[i];
        }
        if(b>=0)assert(sum==b*3);
    }
    Graph<M+1> ext(int v) const{
        Graph<M+1> g;
        for(int i=0;i<M;i++)g.r[i]=r[i]|(((v>>i)&1)<<M);
        g.r[M]=v;
        g.init(-1);
        return g;
    }
    // If the new vertex is p, t_i = # negative triangles through p and i.
    // The number of negative 4-cycles through p with opposite vertex i is
    // t_i * (M-1-t_i). No false equality can cause an early rejection.
    inline U filter(int v)const{
        U val=0;
        int s=0,q=0;
        for(int i=0;i<M;i++){
            int h=pc(r[i]^v);
            int t=((v>>i)&1)?M-h:h;
            s+=t;q+=t*(M-1-t);
            val+=salt[d[i]+t];
        }
        return val+mix64(U(s)*65536+q);
    }
    using Profile=array<array<int,3>,M>;
    Profile tag(int L) const{
        int t[M][M]{};
        Profile w{};
        for(int i=0;i<M;i++){
            for(int j=0;j<M;j++)t[i][j]=i==j?M-1:sign(i,j)*(M-2-2*count(i,j));
        }
        int trace=0;
        for(int i=0;i<M;i++)trace+=(M-1)*(M-2)-4*d[i];
        for(int i=0;i<M;i++){
            int q=0,z=0;
            for(int j=0;j<M;j++){
                q+=t[i][j]*t[i][j];
                if(L==5)for(int k=0;k<j;k++)
                    z+=2*t[i][j]*t[i][k]*sign(j,k);
            }
            // (S^4)_ii = 2*(M-1)^2-(M-1) + (M-1)_3 - 4 V_i(4).
            q=(M-1)*(M-2)*(M-3)+(2*M-3)*(M-1)-q;
            if(L==5)
                z=(M-1)*(M-2)*(M-3)*(M-4)-z+(4*M-10)*((M-1)*(M-2)-4*d[i])+trace;
            assert(q>=0&&z>=0&&q%4==0&&z%4==0);
            w[i]={d[i],q/4,z/4};
        }
        sort(w.begin(),w.end());
        return w;
    }
};
struct Result{
    U hits=0,survive4=0;
    vector<pair<int,int>> pairs;
};
template<int M>
void solve(Task t,Result& out){
    constexpr int SIZE=1<<(M-1);
    Graph<M> a(t.g,t.b3),b(t.h,t.b3);
    int head[2*SIZE],next[SIZE];
    U key[SIZE];
    fill(head,head+2*SIZE,-1);
    for(int x=0;x<SIZE;x++){
        U w=key[x]=a.filter(2*x);
        int k=w&(2*SIZE-1);
        next[x]=head[k];head[k]=x;
    }
    for(int y=0;y<SIZE;y++){
        U w=b.filter(2*y);
        for(int x=head[w&(2*SIZE-1)];x!=-1;x=next[x]){
            if(key[x]!=w)continue;
            out.hits++;
            auto u=a.ext(2*x),v=b.ext(2*y);
            if(u.tag(4)!=v.tag(4))continue;
            out.survive4++;
            if(u.tag(5)==v.tag(5))out.pairs.emplace_back(2*x,2*y);
        }
    }
}
int main(int argc,char**argv){
    assert(argc==5);
    int n=stoi(argv[1]),threads=stoi(argv[4]);
    assert(n>=12&&n<=14&&threads>=1&&threads<=32);
    ifstream f(argv[2]);ofstream g(argv[3]);
    assert(f&&g);
    for(int i=0;i<128;i++)salt[i]=mix64(i+113);
    string line;
    vector<Task> ts;
    int row=0,wcount=0;
    while(getline(f,line)){
        if(line.empty())continue;
        row++;
        istringstream z(line);
        string token;int h;
        z>>h;assert(h>=2&&h<=5);
        if(n<14){z>>token;assert(token=="NCV");}
        int b[14]{};
        for(int j=3;j<n;j++)z>>b[j];
        int w=(n==12||b[3]*12==(n-1)*(n-2)*(n-3))?1:2;
        if(n<14){z>>token;assert(token=="classes");}
        Code r[5]{};
        for(int i=0;i<h;i++){
            z>>r[i].a;
            if(n==14){char c;z>>c>>r[i].b;assert(c==',');}
            assert(z);
            for(int j=0;j<i;j++){
                ts.push_back({r[j],r[i],row,b[3],b[4]});
                wcount+=w;
            }
        }
        assert(!(z>>token));
    }
    assert(f.eof()&&wcount==(n==12?2608:n==13?39068:463808));
    cout<<"n "<<n<<" input rows "<<row<<" pairs "<<ts.size()<<" weighted "<<wcount<<endl;
    U hits=0,ties=0,out=0;
    const int B=4096;
    vector<Result> info(B);
    for(int pos=0;pos<int(ts.size());pos+=B){
        int m=min(B,int(ts.size())-pos);
        #pragma omp parallel for num_threads(threads) schedule(dynamic,8)
        for(int j=0;j<m;j++){
            info[j]={};
            Task task=ts[pos+j];
            if(n==14)solve<13>(task,info[j]);
            if(n==13)solve<12>(task,info[j]);
            if(n==12)solve<11>(task,info[j]);
        }
        for(int j=0;j<m;j++){
            Task t=ts[pos+j];auto &s=info[j];
            hits+=s.hits;ties+=s.survive4;out+=s.pairs.size();
            for(auto [x,y]:s.pairs)g<<n<<" "<<t.line<<" "<<t.g.a<<" "<<t.g.b<<" "<<x<<" "
                                     <<t.h.a<<" "<<t.h.b<<" "<<y<<"\n";
        }
        g.flush();assert(g);
        if((pos==0||pos%(8*B)==0)&&pos+m<int(ts.size()))cout<<"examined "<<pos+m<<" through5 "<<out<<endl;
    }
    cout<<"row extensions "<<(ts.size()*(1ULL<<(n-1)))<<" filter "<<hits
        <<" through4 "<<ties<<" through5 "<<out<<endl;
    cout<<"PASS"<<endl;
}
