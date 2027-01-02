// Matching parity for odd orders; unsigned matchings in the negative graph.
// Link to NCV via binary congruences is tested, not assumed.
// Run from the project root with the 'results' directory as argv[1].
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
using U=uint32_t;
using L=uint64_t;
struct Poly{
    int r;
    U adj[13]{};
    U seen[4096]{};
    U memo[4096]{};
    unsigned stamp=0;
    U mm(U v){
        if(!v)return 1;
        if(seen[v]==stamp)return memo[v];
        seen[v]=stamp;
        int i=__builtin_ctz(v);
        v&=v-1;
        U a=mm(v);
        for(U b=adj[i]&v;b;b&=b-1)a^=mm(v^(b&-b))<<1;
        return memo[v|(1U<<i)]=a;
    }
    U operator()(L code,U last,int b3){
        ++stamp;
        for(int i=0;i<r;i++)adj[i]=0;
        int h=0;
        for(int i=0;i<r;i++)for(int j=0;j<i;j++){
            bool t;
            if(i==11)t=last>>(j+1)&1;
            else {t=code&1;code>>=1;}
            if(t){
                adj[i]|=1U<<j;
                adj[j]|=1U<<i;
                h++;
            }
        }
        assert(!code);
        int tri=h;
        for(int i=1;i<r;i++)for(int j=0;j<i;j++){
            U e=adj[i]^adj[j];
            if(adj[i]>>j&1)e=~e;
            tri+=__builtin_popcount(e&((1U<<j)-1));
        }
        assert(tri==b3);
        return mm((1U<<r)-1);
    }
};
U predict(long long n,long long b[]){
    using I=long long;
    I x=b[4]-(n-3)*b[3],y=b[5]-(n-4)*b[4];
    I w=b[7]-2*(n-6)*b[6]+(n-6)*(n-5)*b[5];
    assert(x%4==0&&y%4==0&&w%16==0);
    x/=4;y/=4;w/=16;
    I u=b[3]&1,v=((b[3]-(n-2)*u)/2)&1;
    I a=(x+(u+1)*v)&1;
    I h=(y*(y-1)/2+u*x+(n-3)/2*v)&1;
    I s=(w+u*h+(u+v)*a)&1;
    return U(1+2*u+4*v+8*a+16*h+32*s);
}
int main(int argc,char**argv){
    string path=argc>1?argv[1]:"results";
    for(int n:{9,11,13}){
        ifstream f(path+"/collisions_"+to_string(n)+(n==13?"_0_143":"")+".txt");
        assert(f);
        string line;L count=0,groups=0;
        Poly A;A.r=n-1;
        map<int,int> freq;
        map<int,string> shows;
        L hist[5]{}, single=0, checked=0, joined=0;
        L totalclass=0, totalb=0;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream ss(line);
            int k;long long b[14]{};string buf;
            ss>>k;
            if(n!=13){ss>>buf;assert(buf=="NCV");}
            for(int j=3;j<=n;j++)ss>>b[j];
            U guess=predict(n,b);
            if(n!=13){ss>>buf;assert(buf=="classes");}
            // Only b3 <= 143 is stored for n=13. Verify the missing
            // half directly by flipping the signs and normalizing the root.
            assert(n!=13||b[3]<=143);
            const int mult=n==13&&b[3]<143?2:1;
            long long both[14]{},fall=1;
            for(int j=1;j<=n;j++){
                fall*=n-j+1;
                if(j>=3)both[j]=j%2?fall/(2*j)-b[j]:b[j];
            }
            U mirror=predict(n,both);
            vector<U> rows, opp;
            assert(2<=k&&k<=4);
            U parts[2]{};
            for(int i=0;i<k;i++){
                L code;U top=0;
                ss>>code;
                if(n==13){char sep;ss>>sep>>top;assert(sep==','&&!(top&1)&&top<4096);}
                assert(ss);
                U u=A(code,top,int(b[3]));
                assert((u&63U)==guess);
                U vfull=A(code^((1ULL<<((n==13?55:(n-1)*(n-2)/2)))-1),
                          top^(n==13?4094U:0U),int(both[3]));
                assert((vfull&63U)==mirror);
                U polynomial=0;
                for(int r=0;r<=n/2;r++)polynomial=(polynomial^(polynomial<<1))^((u>>r)&1);
                U rev=0;
                for(int r=0;r<=n/2;r++)rev|=((polynomial>>r)&1)<<(n/2-r);
                assert(vfull==rev);
                for(size_t a=0;a<rows.size();++a){
                    int d=rows[a]^u;
                    assert(d==int(opp[a]^vfull));
                    assert(d==0||(d==64&&n==13));
                    freq[d]+=mult;count+=mult;checked++;
                    if(d&&!shows.count(d))shows[d]=line;
                }
                rows.push_back(u);
                opp.push_back(vfull);
                parts[u>>6]++;
            }
            assert(!(ss>>buf));
            groups+=mult;
            for(U h:parts)if(h){
                hist[h]+=mult;
                if(h==1)single+=mult;
                totalclass+=h*mult;
                totalb+=mult;
            }
            if(parts[0]&&parts[1])joined+=mult;
        }
        cout<<n<<" groups "<<groups<<" pairs "<<count;
        for(auto [d,t]:freq)cout<<"  xor "<<d<<" count "<<t;
        cout<<endl;
        cout<<"stored pairs "<<checked<<" classes "<<totalclass<<" split groups "<<joined
            <<" new distinct "<<totalb<<" new singles "<<single<<" refined sizes";
        for(int r=1;r<=4;++r)cout<<" "<<r<<":"<<hist[r];
        cout<<endl;
        assert(totalb==groups+joined);
        for(auto [d,s]:shows)cout<<"example "<<d<<" "<<s<<endl;
        assert(count==(n==9?22:n==11?2608:463808));
        assert(n!=13||(totalclass==925796&&groups==462618&&checked==244714));
    }
}
