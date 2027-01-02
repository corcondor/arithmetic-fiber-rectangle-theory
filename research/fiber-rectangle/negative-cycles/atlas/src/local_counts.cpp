// Refine the recorded full NCV fibers by unlabelled local counts.
// g++ -O3 -std=c++17 local_counts.cpp -o local_counts
// ./local_counts results local_residual.txt [verify_all]
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include <numeric>
#include <utility>

#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using U=uint64_t;
constexpr int N=13;
struct Node {
    int n;
    U low;
    int high;
    int s[N][N]{},c[N][N]{},q[N][N]{},d[N]{},v[N]{},B[N][N]{};
    explicit Node(int n,U low,int high,int b3,int b4): n(n),low(low),high(high){
        int bit=0;
        for (int j=1;j<n;j++)for(int i=0;i<j;++i){
            int x=!i?0:(j==12?(high>>i)&1:(low>>(bit++))&1);
            s[i][j]=s[j][i]=x;
        }
        assert(!(low>>bit));
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
            if(tri(i,j,k)){
                d[i]++;d[j]++;d[k]++;
                c[i][j]++;c[j][i]++;
                c[i][k]++;c[k][i]++;
                c[j][k]++;c[k][j]++;
            }
        }
        assert(accumulate(d,d+n,0)==3*b3);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            int x=(n-3)*c[i][j]+2*d[i];
            for(int k=0;k<n;k++)if(k!=i&&k!=j&&tri(i,j,k))x-=2*c[i][k];
            q[i][j]=x;
            B[i][j]=x+c[i][j]*(n-2-c[i][j]);
            v[i]+=x;
        }
        for(int i=0;i<n;i++){
            assert(v[i]%2==0);v[i]/=2;
            for(int j=0;j<i;j++)assert(q[i][j]==q[j][i]);
        }
        assert(accumulate(v,v+n,0)==4*b4);
        if(n%2==1)for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            assert(((c[0][i]+c[0][j]+c[i][j])&1)==s[i][j]);
        }
    }
    int tri(int a,int b,int t)const{return s[a][b]^s[b][t]^s[t][a];}
    int mark(int i)const{return 10000*d[i]+v[i];}
    bool distinct()const{
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(mark(i)==mark(j))return false;
        return true;
    }
    vector<U> key(int t)const{
        vector<U> z;
        z.reserve(n*(n-1)/2);
        if(t==0)return z;
        if(t==1||t==2||t==3||t==9){
            for(int i=0;i<n;i++){
                if(t==1)z.push_back(d[i]);
                if(t==2)z.push_back(v[i]);
                if(t==3)z.push_back(mark(i));
                if(t==9){
                    array<int,N> a{};
                    copy_n(c[i],n,a.begin());sort(a.begin(),a.end());
                    U w=0;for(int b:a)w=w*16+b;
                    z.push_back(w);
                }
            }
        }else for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            const int x=min(mark(i),mark(j)),y=max(mark(i),mark(j));
            if(t==4)z.push_back(c[i][j]);
            if(t==5)z.push_back(10000*c[i][j]+q[i][j]);
            if(t==6)z.push_back((U(100*min(d[i],d[j])+max(d[i],d[j])))*16+c[i][j]);
            if(t==7||t==8)z.push_back(((U(x)*1000000+y)*16+c[i][j])*(t==8?1024:1)+(t==8?B[i][j]:0));
        }
        sort(z.begin(),z.end());return z;
    }
    // Twice the signed sum of simple 5-cycles through i is
    // (S^5)_ii - (4n-10)(S^3)_ii - tr(S^3).
    array<int,N> fifth()const{
        int sq[N][N]{},tr=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            sq[i][j]=i==j?n-1:(1-2*s[i][j])*(n-2-2*c[i][j]);
        for(int i=0;i<n;i++)tr+=(n-1)*(n-2)-4*d[i];
        array<int,N> z{};
        const int t=(n-1)*(n-2)*(n-3)*(n-4);
        for(int i=0;i<n;i++){
            int w=0;
            for(int j=0;j<n;j++)for(int k=0;k<j;k++)
                w+=2*sq[i][j]*(1-2*s[j][k])*sq[i][k];
            w-=(4*n-10)*((n-1)*(n-2)-4*d[i])+tr;
            assert((t-w)%4==0);z[i]=(t-w)/4;
        }
        return z;
    }
    vector<array<int,2>> shortvert()const{
        auto a=fifth();
        vector<array<int,2>> z;
        for(int i=0;i<n;i++)z.push_back({mark(i),a[i]});
        sort(z.begin(),z.end());
        return z;
    }
    vector<array<int,9>> refined(int which) const {
        int g[N][N]{},w[N]{},joint[N][N]{};
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            int a=0,b=0;
            for(int k=0;k<n;k++)if(k!=i&&k!=j)
              for(int l=0;l<n;l++)if(l!=i&&l!=j&&l!=k)
                for(int r=0;r<n;r++)if(r!=i&&r!=j&&r!=k&&r!=l){
                    a+=s[i][j]^s[j][k]^s[k][l]^s[l][r]^s[r][i];
                    b+=s[i][k]^s[k][j]^s[j][l]^s[l][r]^s[r][i];
                }
            g[i][j]=a;joint[i][j]=a+b;
            w[i]+=a;w[j]+=a;
        }
        for(int i=0;i<n;i++){assert(w[i]%2==0);w[i]/=2;}
        auto test=fifth();
        for(int i=0;i<n;i++)assert(test[i]==w[i]);
        vector<array<int,9>> out;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            array<int,9> z{};
            z[0]=c[i][j];z[1]=q[i][j];
            if(which==5){z[2]=g[i][j];}
            else{
                pair<int,int> x={mark(i),which==10?w[i]:0},y={mark(j),which==10?w[j]:0};
                if(y<x)swap(x,y);
                z[2]=x.first;z[3]=x.second;z[4]=y.first;z[5]=y.second;
                z[6]=joint[i][j];
            }
            out.push_back(z);
        }
        sort(out.begin(),out.end());
        return out;
    }

    void check()const{
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            int a=0,b=0;
            for(int k=0;k<n;k++)if(k!=i&&k!=j)
             for(int l=0;l<n;l++)if(l!=i&&l!=j&&l!=k){
                 a+=s[i][j]^s[j][k]^s[k][l]^s[l][i];
                 if(k<l)b+=s[i][k]^s[k][j]^s[j][l]^s[l][i];
             }
            assert(a==q[i][j]&&a+b==B[i][j]);
        }
    }
};
struct Stat{
    long long cls=0,groups=0,loss=0,pairs=0,uniqueprofiles=0;
    int mx=1;
    void add(int h,int w,bool good){
        if(h<2)return;
        groups+=w;cls+=w*h;loss+=w*(h-1);pairs+=w*h*(h-1)/2;mx=max(mx,h);
        uniqueprofiles+=good*w*h;
    }
};
int main(int argc,char**argv){
    assert(argc>=3);
    ofstream res(argv[2]);assert(res);
    int expected[]={0,0,0,0,0,0,0,0,19,44,1007,5150,77051,925796};
    cout<<"n invariant groups classes excess pairs max distinct_profiles"<<endl;
    for(int n=8;n<=13;n++){
        const string name=string(argv[1])+"/collisions_"+to_string(n)+
                   (n==12?"_0_110":n==13?"_0_143":"")+".txt";
        ifstream f(name);assert(f);
        array<Stat,10> stats{};
        array<Stat,4> extra{};
        string line;
        int pos=0;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream in(line);
            int m,x[14]{};
            string tag;
            in>>m;
            if(n!=13){in>>tag; assert(tag=="NCV");}
            for(int j=3;j<=n;j++)in>>x[j];
            if(n!=13){in>>tag;assert(tag=="classes");}
            int w=(n<=11||12*x[3]==n*(n-1)*(n-2))?1:2;
            vector<Node> block;
            block.reserve(m);
            for(int u=0;u<m;u++){
                U code;int high=0;
                in>>code;
                if(n==13){char comma;in>>comma>>high;assert(comma==',');}
                assert(in);
                block.emplace_back(n,code,high,x[3],x[4]);
                if(pos<4||pos%127==0||argc>3)block.back().check();
            }
            assert(!(in>>tag));
            for(int t=0;t<10;t++){
                vector<pair<vector<U>,int>> a;
                a.reserve(m);
                for(int i=0;i<m;i++)a.emplace_back(block[i].key(t),i);
                sort(a.begin(),a.end());
                for(int i=0,j;i<m;i=j){
                    j=i+1;while(j<m&&a[j].first==a[i].first)++j;
                    bool good=true;
                    for(int h=i;h<j;h++)if(!block[a[h].second].distinct())good=false;
                    stats[t].add(j-i,w,good);
                    if(t==3&&j-i>1){
                        vector<pair<vector<array<int,2>>,int>> b;
                        for(int h=i;h<j;h++){
                            int id=a[h].second;
                            b.emplace_back(block[id].shortvert(),id);
                        }
                        sort(b.begin(),b.end());
                        for(int u=0,v;u<(int)b.size();u=v){
                            v=u+1;while(v<(int)b.size()&&b[v].first==b[u].first)v++;
                            extra[3].add(v-u,w,false);
                            if(v-u>1){
                                res<<n<<" 13 "<<w<<" "<<pos+1;
                                for(int t0=u;t0<v;t0++){auto& g=block[b[t0].second];res<<" "<<g.low<<","<<g.high;}
                                res<<"\n";
                            }
                        }
                    }
                    if((t==5||t==8)&&j-i>1){
                        auto stage=[&](int r){
                            vector<pair<vector<array<int,9>>,int>> b;
                            for(int h=i;h<j;h++){
                                int id=a[h].second;if(r==10||r==8||r==5)b.emplace_back(block[id].refined(r),id);
                            }
                            sort(b.begin(),b.end());
                            for(int u=0,v;u<(int)b.size();u=v){
                                v=u+1;while(v<(int)b.size()&&b[v].first==b[u].first)v++;
                                int idx=(r==5?0:r==8?1:2);
                                extra[idx].add(v-u,w,false);
                                if(v-u>1){
                                    res<<n<<" "<<r<<" "<<w<<" "<<pos+1;
                                    for(int t0=u;t0<v;t0++){auto& g=block[b[t0].second];res<<" "<<g.low<<","<<g.high;}
                                    res<<"\n";
                                }
                            }
                        };
                        if(t==5)stage(5);
                        if(t==8){
                            stage(8);stage(10);
                            res<<n<<" "<<0<<" "<<w<<" "<<pos+1;
                            for(int h=i;h<j;h++){auto& g=block[a[h].second];res<<" "<<g.low<<","<<g.high;}
                            res<<"\n";
                        }
                    }
                    if(n%2&&t==7&&good)assert(j==i+1);
                }
            }
            ++pos;
        }
        assert(f.eof()&&stats[0].cls==expected[n]);
        int a=0;
        for(auto& s:stats)cout<<n<<" "<<a++<<" "<<s.groups<<" "<<s.cls<<" "
                  <<s.loss<<" "<<s.pairs<<" "<<s.mx<<" "<<s.uniqueprofiles<<"\n";
        for(auto& s:extra)cout<<n<<" "<<a++<<" "<<s.groups<<" "<<s.cls<<" "
                  <<s.loss<<" "<<s.pairs<<" "<<s.mx<<" -1\n";
        cout.flush();res.flush();
    }
    cout<<"PASS"<<endl;
}
