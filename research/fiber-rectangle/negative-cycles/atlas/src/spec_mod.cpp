// Independent: individual principal-submatrix polynomials by similarity to
// upper Hessenberg form over F_(2^31-1). Integer lift is unique for n<=13.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <set>
using namespace std;
using u=uint32_t;
using U=uint64_t;
using Seq=array<int,14>;
constexpr u prime=(1u<<31)-1;
inline u add(u x,u y){u a=x+y;return a>=prime?a-prime:a;}
inline u sub(u x,u y){return x>=y?x-y:x+prime-y;}
inline u mul(u x,u y){
    U a=U(x)*y;
    return add(u(a&prime),u(a>>31));
}
inline u inverse(u x){
    assert(x);
    if(x==1||x==prime-1)return x;
    u a=1;
    for(u k=prime-2;k;k>>=1,x=mul(x,x))if(k&1)a=mul(a,x);
    return a;
}
struct Graph{
    int n;
    int g[13][13]{};
    Graph(int n,U bits,u tail):n(n){
        for(int h=0;h<n;h++)for(int l=0;l<h;l++){
            int neg=0;
            if(l>0)neg=h>=12?int(tail>>l&1):int(bits>>((h-1)*(h-2)/2+l-1)&1);
            g[l][h]=g[h][l]=neg?-1:1;
        }
    }
    int incident_sq(int b)const{
        int h[13]{};
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
            if(g[i][j]*g[j][k]*g[k][i]<0){
                ++h[i];++h[j];++h[k];--b;
            }
        }
        assert(b==0);
        int s=0;for(int x:h)s+=x*x;
        return s;
    }
    Seq poly(int drop=-1)const{
        u mat[13][13],c[14][14]{};
        int m=n-(drop>=0);
        for(int i=0;i<m;i++)for(int j=0;j<m;j++){
            int a=g[i+(drop>=0&&i>=drop)][j+(drop>=0&&j>=drop)];
            mat[i][j]=(a<0?prime-1:u(a));
        }
        for(int l=0;l+2<m;l++){
            int k=l+1;
            if(!mat[k][l]){
                int r=k+1;while(r<m&&!mat[r][l])++r;
                if(r==m)continue;
                for(int t=0;t<m;t++)swap(mat[k][t],mat[r][t]);
                for(int t=0;t<m;t++)swap(mat[t][k],mat[t][r]);
            }
            u iv=inverse(mat[k][l]);
            for(int i=k+1;i<m;i++){
                if(!mat[i][l])continue;
                u q=mul(iv,mat[i][l]);
                mat[i][l]=0;
                for(int j=k;j<m;j++)mat[i][j]=sub(mat[i][j],mul(q,mat[k][j]));
                for(int j=0;j<m;j++)mat[j][k]=add(mat[j][k],mul(q,mat[j][i]));
            }
        }
        c[0][0]=1;
        for(int i=0;i<m;i++){
            for(int j=0;j<=i;j++)c[i+1][j+1]=c[i][j];
            u prod=1;
            for(int k=i;k>=0;k--){
                u w=mul(prod,mat[k][i]);
                if(w)for(int j=0;j<=k;j++)c[i+1][j]=sub(c[i+1][j],mul(w,c[k][j]));
                if(k)prod=mul(prod,mat[k][k-1]);
                if(!prod)break;
            }
        }
        Seq out{};
        for(int j=0;j<=m;j++){
            u x=c[m][m-j];out[j]=x>prime/2?int(x)-int(prime):int(x);
        }
        assert(out[0]==1&&out[1]==0&&out[2]==-m*(m-1)/2);
        return out;
    }
};
int main(int argc,char **argv){
    string base=(argc>1?argv[1]:"../results");
    for(int n=8;n<=13;n++){
        string tag=n==12?"_0_110":n==13?"_0_143":"";
        ifstream in(base+"/collisions_"+to_string(n)+tag+".txt");
        assert(in);
        int groups=0,classes=0,pairs=0;
        int cls[5]{},cnt[5]{},diff[14]{},same[14]{},over[14]{},combined_roots[14]{};
        string s;
        while(getline(in,s)){
            if(s.empty())continue;
            if(n<13){
                auto t=s.find("NCV");assert(t!=string::npos);s.replace(t,3,"");
                t=s.find("classes");assert(t!=string::npos);s.replace(t,7,"");
            }else replace(s.begin(),s.end(),',',' ');
            istringstream rd(s);int m,b;rd>>m>>b;assert(m>=2&&m<=6);
            for(int k=4;k<=n;k++) {U a;rd>>a;}
            int w=(n>=12 && 12*b<n*(n-1)*(n-2))?2:1;
            groups+=w;classes+=w*m;
            vector<Seq> full;
            vector<vector<Seq>> cards(m);
            vector<int> inc;
            for(int i=0;i<m;i++){
                U bits;u tail=0;rd>>bits;if(n==13)rd>>tail;assert(rd);
                Graph g(n,bits,tail);
                inc.push_back(g.incident_sq(b));
                full.push_back(g.poly());
                for(int j=0;j<n;j++)cards[i].push_back(g.poly(j));
            }
            string remain;assert(!(rd>>remain));
            for(int i=0;i<m;i++){
                bool flags[5]{},root[13]{};
                for(int j=0;j<m;j++)if(i!=j){
                    int a=0;while(a<=n&&full[i][a]==full[j][a])a++;
                    if(a==n+1)a=0;
                    assert(a==0||a>=6);
                    assert(full[i][6]-full[j][6]==-8*(inc[i]-inc[j]));
                    unsigned used=0;int overlap=0;
                    for(int r=0;r<n;r++)for(int t=0;t<n;t++)if(cards[i][r]==cards[j][t]){
                        if(!a)root[r]=true;
                        if((used>>t)&1)continue;
                        ++overlap;
                        used|=1u<<t;break;
                    }
                    bool cond[]={a==0,overlap>0,a==0&&overlap>0,overlap==n,a==0||a>6};
                    for(int t=0;t<5;t++)if(cond[t]){
                        flags[t]=true;
                        if(i<j)cnt[t]+=w;
                    }
                    if(i<j){
                        pairs+=w;diff[a]+=w;over[overlap]+=w;if(!a)same[overlap]+=w;
                    }
                }
                for(int t=0;t<5;t++)if(flags[t])cls[t]+=w;
                int k=0;for(bool r:root)k+=r;
                combined_roots[k]+=w;
            }
        }
        cout<<"n "<<n<<" groups "<<groups<<" classes "<<classes<<" pairs "<<pairs<<"\n";
        auto write=[&](string name,int *p,int z){
            cout<<name;for(int i=0;i<z;i++)cout<<" "<<p[i];cout<<"\n";
        };
        write("classes-full-card-both-deck-six",cls,5);write("pairs-full-card-both-deck-six",cnt,5);
        write("first-difference",diff,n+1);write("deck-overlap",over,n+1);
        write("full-and-overlap",same,n+1);
        write("roots-any-partner",combined_roots,n+1);
        cout<<flush;
    }
}
