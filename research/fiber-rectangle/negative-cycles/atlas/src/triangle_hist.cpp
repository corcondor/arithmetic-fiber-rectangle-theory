// Group the precomputed NCV coincidences by negative triangle degree modulo m.
// Use the lower half read from disk and its sign reverse for n=12,13.
// g++ -O2 -std=c++17 triangle_hist.cpp -o triangle_hist
// ./triangle_hist results
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using L=long long;
using V=array<int,13>;
using F=array<int,4>;
struct Item {V t; int e; string code;};
const int cmp[]={2,4,8,16,32,64,128};
Item degrees(int n, uint64_t z, int top, int b3){
    Item w{};
    w.code=to_string(z)+(top?","+to_string(top):"");
    int a[13][13]={},d[13]={}; int e=0;
    for(int j=2;j<n;j++)for(int i=1;i<j;i++){
        int t=j==12?(top>>i)&1:z&1;
        if(j<12)z>>=1;
        a[i][j]=a[j][i]=t;
        d[i]+=t;d[j]+=t;e+=t;
    }
    assert(!z);
    int eu=0;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++){
        if(n&1)eu+=a[i][j]^((d[i]^d[j])&1);
        if(!a[i][j])continue;
        for(int k=0;k<n;k++)if(i!=k&&j!=k){
            w.t[k]+=1-2*(a[i][k]^a[j][k]);
        }
    }
    // Direct triple loop and incidence double count.
    V t{};
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
        int u=a[i][j]^a[j][k]^a[k][i];
        t[i]+=u;t[j]+=u;t[k]+=u;
    }
    for(int i=0;i<n;i++){
        // A triangle contributes a negative edge opposite i, plus
        // the number of unordered pairs with exactly one negative edge at i.
        w.t[i]+=d[i]*(n-1-d[i]);
        assert(t[i]==w.t[i]);
        assert(((t[i]^(e+(n-3)*d[i]))&1)==0);
    }
    assert(accumulate(t.begin(),t.end(),0)==3*b3);
    sort(w.t.begin(),w.t.begin()+n);
    w.e=eu;
    return w;
}
int main(int argc,char**argv) {
    const string root=argc>1?argv[1]:"results";
    const int pairs[]={11,22,599,2608,39068,463808};
    const int withh[]={0,0,27,866,5140,167138};
    for(int n=8;n<=13;n++){
        if(argc>2&&n>stoi(argv[2]))break;
        ifstream f(root+"/collisions_"+to_string(n)+(n==12?"_0_110":n==13?"_0_143":"")+".txt");
        assert(f);
        string line;
        L g=0,p=0,q=0,h=0,zeros=0,evenseries=0;
        map<int,L> mcount,eo;
        map<F,L> count;
        map<F,string> ex;
        int gE=0,gT=0;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream in(line); string z; int k;
            L b[14]={};
            in>>k;
            if(n!=13){in>>z;assert(z=="NCV");}
            for(int j=3;j<=n;j++)in>>b[j];
            if(n!=13){in>>z;assert(z=="classes");}
            int mult=1;
            if(n>=12){assert(12*b[3]<=n*(n-1)*(n-2));if(12*b[3]<n*(n-1)*(n-2))mult++;}
            g+=mult;
            vector<Item> a;
            for(int r=0;r<k;r++){
                uint64_t code;int top=0;
                in>>code;
                if(n==13){char sep;in>>sep>>top;assert(sep==','&&top%2==0&&top<4096);}
                assert(in);
                a.push_back(degrees(n,code,top,int(b[3])));
            }
            assert(!(in>>z));
            for(int side=0;side<mult;side++){
                if(side){
                    int t=(n-1)*(n-2)/2;
                    for(auto &x:a){
                        for(int i=0;i<n;i++)x.t[i]=t-x.t[i];
                        reverse(x.t.begin(),x.t.begin()+n);
                        if(n&1)x.e=n*(n-1)/2-x.e;
                    }
                    L s=1;for(int j=1;j<=n;j++){s*=n-j+1;if(j>=3&&j%2)b[j]=s/(2*j)-b[j];}
                }
                vector<F> C;
                for(auto &x:a){
                    F c{}; for(int i=0;i<n;i++)c[x.t[i]&3]++;
                    if(!(n&1)){
                        int N1=c[1]+c[3],N2=0;
                        for(int s=0;s<4;s++){
                            assert(c[s]%2==0);
                            int z=int(b[3])-s-(n-3)*(s%2);
                            assert(z%2==0);
                            if((z/2)%2)N2+=c[s];
                        }
                        assert((N1-(n+1)*b[3]-(b[6]-(n-5)*b[5])/2)%8==0);
                        assert((N2-(b[5]-(n-4)*b[4])/4)%4==0);
                        evenseries++;
                    }else for(int i=0;i<n;i++)assert((x.t[i]-b[3])%2==0);
                    C.push_back(c);
                }
                for(int i=0;i<k;i++)for(int j=0;j<i;j++){
                    p++;
                    F c{};for(int u=0;u<4;u++)c[u]=C[i][u]-C[j][u];
                    count[c]++; if(!ex.count(c))ex[c]=a[i].code+" - "+a[j].code+" side "+to_string(side);
                    if(n%2){
                        gE=gcd(gE,abs(a[i].e-a[j].e));
                        eo[a[i].e-a[j].e]++;
                    }
                    int s=0;
                    for(int r=0;r<n;r++)s+=a[i].t[r]*a[i].t[r]-a[j].t[r]*a[j].t[r];
                    gT=gcd(gT,abs(s));
                    if(!s)zeros++;
                    if(a[i].t==a[j].t)h++;
                    for(int m:cmp){
                        V u{},v{};
                        for(int r=0;r<n;r++){u[r]=a[i].t[r]%m;v[r]=a[j].t[r]%m;}
                        sort(u.begin(),u.begin()+n);sort(v.begin(),v.begin()+n);
                        mcount[m]+=u==v;
                    }
                    if(c==F{})q++;
                }
            }
        }
        assert(p==pairs[n-8]&&h==withh[n-8]&&mcount[4]==q&&mcount[128]==h);
        cout<<"n "<<n<<" full groups "<<g<<" pairs "<<p<<" h same "<<h<<" sumsq same "<<zeros<<" gcd squares "<<gT<<" Euler gcd "<<gE<<" even cases "<<evenseries<<endl;
        cout<<"equal residues";for(auto [m,c]:mcount)cout<<" "<<m<<":"<<c;cout<<endl;
        if(n&1){cout<<"Euler differences";for(auto [d,c]:eo)cout<<" "<<d<<":"<<c;cout<<endl;}
        for(auto [c,t]:count){
            cout<<"delta";for(int s:c)cout<<" "<<s;
            cout<<" count "<<t<<" example "<<ex[c]<<endl;
        }
    }
    cout<<"PASS"<<endl;
}
