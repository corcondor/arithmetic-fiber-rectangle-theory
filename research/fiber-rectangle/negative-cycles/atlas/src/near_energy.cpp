// Count the simultaneous differences of S and P in the entire integer cube.
// This is an experiment for (E.4) and (E.9), not a count of switching classes.
// g++ -std=c++17 -O3 -ftrapv near_energy.cpp -o near_energy
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Keep assertions enabled
#endif
using I=long long;
using Large=__int128;
string dec(Large x){
    string s;
    do{s+=char('0'+int(x%10));x/=10;}while(x);
    reverse(s.begin(),s.end());return s;
}
void calc(int n,bool full){
    assert(n>=1&&n<=100);
    int P=n*n*n,S=3*n*n;
    map<pair<int,int>,int> mult;
    for(int i=0;i<=n;i++)for(int j=0;j<=i;j++)for(int k=0;k<=j;k++){
        int u=i*i+j*j+k*k,w=i*j*k;
        int count=i==k?1:(i==j||j==k?3:6);
        count<<=((i!=0)+(j!=0)+(k!=0));
        if(w){mult[{u,w}]+=count/2;mult[{u,-w}]+=count/2;}
        else mult[{u,0}]+=count;
    }
    vector<vector<pair<int,int>>> level(S+1);
    I size=0;
    for(auto &kv:mult){
        auto [s,p]=kv.first;
        level[s].emplace_back(p,kv.second);
        size+=kv.second;
    }
    assert(size==I(2*n+1)*(2*n+1)*(2*n+1));
    vector<I> row(4*P+1);
    vector<int> touched;
    Large energy=0,nearEnergy=0,exceptional=0;
    I total=0,nearSum=0,maxCount=0,nz=0;
    for(int d=0;d<=(full?S:3*n);d++){
        int factor=d==0?1:2;
        for(int i=d;i<=S;i++){
            for(auto [x,p]:level[i])for(auto [y,q]:level[i-d]){
                int u=x-y+2*P;
                if(!row[u])touched.push_back(u);
                row[u]+=I(p)*q;
            }
        }
        for(int u:touched){
            I m=row[u];assert(m==row[4*P-u]);
            total+=factor*m;
            energy+=Large(factor)*m*m;
            if(d>0&&d<=3*n&&u!=2*P){
                nearSum+=factor*m;
                nearEnergy+=Large(factor)*m*m;
                maxCount=max(maxCount,m);nz+=factor;
            }else if(!d||u==2*P)exceptional+=Large(factor)*m*m;
        }
        for(int u:touched)row[u]=0;
        touched.clear();
    }
    if(full)assert(total==size*size);
    else assert(energy==nearEnergy+exceptional);
    cout<<n<<' '<<size<<' '<<mult.size()<<' '<<nz<<' '<<nearSum<<' '<<maxCount<<' '
        <<dec(nearEnergy)<<' '<<(full?dec(energy):"-")<<endl;
}
int main(int argc,char**argv){
    cout<<"n triples images pairs_in_range sum_m max_m sum_squared_m all_squared_or_missing"<<endl;
    if(argc>1){
        for(int i=1;i<argc;i++){int n=atoi(argv[i]);calc(abs(n),n>0);}
    }else{
        for(int n=1;n<=20;n++)calc(n,true);
        for(int n:{24,28,32})calc(n,true);
        for(int n:{40,48,56,64})calc(n,false);
    }
}
