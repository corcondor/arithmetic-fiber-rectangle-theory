// Direct verification of four matrix statistics on every collision pair.
// No Eulerian-pattern generator or homomorphism evaluator is used here.
// g++ -std=c++17 -O3 scalar.cpp -o scalar
// ./scalar ../atlas/results
#include <array>
#include <cassert>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <numeric>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using Z=long long;
using Values=array<Z,4>;

Values statistics(int n, const string& label){
    size_t pos=label.find(',');
    assert((pos!=string::npos)==(n==13));
    uint64_t lo=stoull(label.substr(0,pos));
    int hi=n==13?stoi(label.substr(pos+1)):0;
    Z a[9][13][13]{};
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){
        int u=min(i,j),v=max(i,j);
        int b=(v-1)*(v-2)/2+u-1;
        if(i==j)continue;
        if(u==0){a[1][i][j]=1;continue;}
        int bit=(v==12?hi>>u:lo>>b)&1;
        a[1][i][j]=1-2*bit;
    }
    for(int h=2;h<=8;h++)
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            for(int k=0;k<n;k++)a[h][i][j]+=a[h/2][i][k]*a[h-h/2][k][j];
    Values z{};
    for(int i=0;i<n;i++){
        z[0]+=a[3][i][i]*a[8][i][i];
        for(int j=0;j<n;j++){
            Z b=a[2][i][j],c=a[3][i][j],d=a[4][i][j];
            z[1]+=b*b*c*d;
            z[2]+=a[3][i][i]*a[1][i][j]*c*a[5][j][j];
            z[3]+=b*c*c*d;
        }
    }
    return z;
}
Z dot(const Values& a,const Values& b){
    Z x=0;
    for(int i=0;i<4;i++)x+=a[i]*b[i];
    return x;
}
int main(int argc,char**argv){
    assert(argc==2);
    vector<Values> deltas;
    Values g{};
    for(int n=8;n<=13;n++){
        string file=string(argv[1])+"/collisions_"+to_string(n)
                   +(n==12?"_0_110":n==13?"_0_143":"")+".txt";
        ifstream f(file);
        assert(f);
        string line;
        auto start=deltas.size();
        int classes=0;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream in(line);
            int count=0;
            in>>count;
            string field;
            if(n!=13){in>>field;assert(field=="NCV");}
            int t;
            in>>t;
            for(int i=4;i<=n;i++)in>>field;
            if(n!=13){in>>field;assert(field=="classes");}
            vector<Values> p;
            while(in>>field)p.push_back(statistics(n,field));
            assert(count>=2&&p.size()==size_t(count));
            classes+=count;
            for(int i=0;i<count;i++)for(int j=0;j<i;j++){
                Values d;
                for(int h=0;h<4;h++){
                    d[h]=p[i][h]-p[j][h];
                    g[h]=gcd(g[h],d[h]);
                }
                assert(d!=Values{});
                deltas.push_back(d);
                if(n>=12&&12*t<n*(n-1)*(n-2)){
                    d[0]=-d[0];d[1]=-d[1];
                    deltas.push_back(d);
                }
            }
        }
        cout<<"n "<<n<<" read "<<classes<<" pairs "<<deltas.size()-start<<endl;
    }
    assert(deltas.size()==506116);
    cout<<"gcd of differences";
    for(auto x:g)cout<<" "<<x;
    cout<<endl;
    // Quotient only the trial stage by parallelism. The selected vector
    // is finally checked on all raw differences, with all multiplicities.
    vector<Values> dirs=deltas;
    for(auto &d:dirs){
        Z g=0;
        for(auto x:d)g=gcd(g,x);
        for(auto x:d)if(x){if(x<0)g=-g;break;}
        for(auto &x:d)x/=g;
    }
    sort(dirs.begin(),dirs.end());
    dirs.erase(unique(dirs.begin(),dirs.end()),dirs.end());
    sort(dirs.begin(),dirs.end(),[](const Values& a,const Values& b){
        auto norm=[](const Values& p){return abs(p[0])+abs(p[1])+abs(p[2])+abs(p[3]);};
        return norm(a)<norm(b);
    });
    cout<<"directions "<<dirs.size()<<endl;
    int tried=0;
    for(int m=1;m<=32;m++){
        for(int i=1;i<=m;i++)for(int j=-m;j<=m;j++)
        for(int k=1;k<=m;k++)for(int l=-m;l<=m;l++){
            if(!j||!l||max({i,abs(j),k,abs(l)})!=m)continue;
            Values w={i,j,k,l};
            tried++;
            bool good=true;
            for(auto &d:dirs)if(dot(w,d)==0){good=false;break;}
            if(!good)continue;
            Z least=(Z(1)<<62),most=0;
            for(auto d:deltas){
                Z z=abs(dot(w,d));
                least=min(least,z);
                most=max(most,z);
                assert(least>0);
            }
            if(least){
                cout<<"tried "<<tried<<" coefficients";
                for(auto x:w)cout<<" "<<x;
                cout<<" min gap "<<least<<" max gap "<<most<<endl;
                cout<<"PASS"<<endl;
                return 0;
            }
        }
    }
    assert(false);
}
