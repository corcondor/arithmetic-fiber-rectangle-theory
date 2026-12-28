// g++ -O3 -std=c++17 response.cpp -o response
// ./response <directory containing collisions_8.txt, ..., collisions_13_0_143.txt>
// C++17. The input tables are obtained from the NCV census. This file never writes to them.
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
using I=long long;
const int M=13;
using Vec=array<I,M>;
using Mat=array<Vec,M>;
using Measures=array<I,8>;
const int totalPairs[]={11,22,599,2608,39068,463808};
const int vertexTies[]={0,0,27,866,5140,167138};
I ch3(I a){return a*(a-1)*(a-2)/6;}
struct Graph {
    Mat s{},color{};
    Vec hist{},edgeHist{};
    I book=0;
    Measures coeff{};
    string label;
    Mat power(int n,const Mat& a){
        Mat b{};
        for(int i=0;i<n;i++)for(int k=0;k<n;k++){
            if(s[i][k]==1)for(int j=0;j<n;j++)b[i][j]+=a[k][j];
            if(s[i][k]==-1)for(int j=0;j<n;j++)b[i][j]-=a[k][j];
        }
        return b;
    }
    Mat deck(int n,int limit=13){
        Mat data{},u=s;
        for(int j=2;j<=min(n,limit);j++){
            u=power(n,u);
            for(int i=0;i<n;i++)data[i][j-1]=u[i][i];
        }
        sort(data.begin(),data.begin()+n);return data;
    }
    Graph(int n,uint64_t z,int top){
        label=to_string(z)+(n==13?","+to_string(top):"");
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            int t=0;
            if(j>=1){if(i==12)t=(top>>j)&1;else{t=z&1;z>>=1;}}
            s[i][j]=s[j][i]=1-2*t;
        }
        assert(!z);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
            if(s[i][j]*s[i][k]*s[j][k]==-1){
                hist[i]++;hist[j]++;hist[k]++;
                color[i][j]++;color[i][k]++;color[j][k]++;
            }
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            I t=color[j][i]=color[i][j];
            edgeHist[t]++;book+=ch3(t)+t*((n-2-t)*(n-3-t)/2);
        }
        Mat a=power(n,s),b=power(n,a),c=power(n,b);
        for(int i=0;i<n;i++){
            I A=n-1,B=b[i][i],C=c[i][i],D=0,E=0,F=0;
            for(int j=0;j<n;j++){
                D+=a[i][j]*b[i][j]; E+=b[i][j]*b[i][j]; F+=c[i][j]*b[i][j];
                if(i!=j)assert(s[i][j]*a[i][j]==n-2-2*color[i][j]);
            }
            assert(B==A*(A-1)-4*hist[i]);
            coeff[3]+=B; coeff[4]+=C-2*A*A; coeff[5]+=D-5*A*B;
            coeff[6]+=E-6*A*C-3*B*B+7*A*A*A;
            coeff[7]+=F-7*A*D-7*B*C+28*A*A*B;
            sort(color[i].begin(),color[i].begin()+n);
        }
        sort(color.begin(),color.begin()+n);
        sort(hist.begin(),hist.begin()+n);
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 2;
    for(int n=8;n<=13;n++){
        string path=string(argv[1])+"/collisions_"+to_string(n)+(n==12?"_0_110":n==13?"_0_143":"")+".txt";
        ifstream f(path);assert(f);
        Graph ref(n,0,0);
        I pairs=0,sameH=0,sameB=0,sameE=0,sameHB=0,sameHE=0,sameLocal=0,sameDeck=0,sameBoth=0,sameRows=0,sameEverything=0;
        string line,exH,exAll,exB;
        int g=0;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream input(line);int k;string sep;I b[14]{};
            input>>k;
            if(n!=13){input>>sep;assert(sep=="NCV");}
            for(int j=3;j<=n;j++)input>>b[j];
            if(n!=13){input>>sep;assert(sep=="classes");}
            int mult=(n>=12&&12*b[3]<n*(n-1)*(n-2))?2:1;
            if(n>=12)assert(12*b[3]<=n*(n-1)*(n-2));
            vector<Graph>A;
            for(int h=0;h<k;h++){
                uint64_t z;int top=0;
                input>>z;
                if(n==13){char co;input>>co>>top;assert(co==','&&top%2==0&&top<4096);}
                assert(input);A.emplace_back(n,z,top);
                auto &q=A.back();
                auto r=q.coeff;
                assert(accumulate(q.hist.begin(),q.hist.end(),0LL)==3*b[3]);
                I e3=0,e4=0,u=0;
                for(int t=0;t<=n-2;t++){
                    e3+=q.edgeHist[t]*t;e4+=q.edgeHist[t]*t*(n-2-t);u+=q.edgeHist[t]*ch3(t);
                }
                assert(e3==3*b[3]&&e4==2*b[4]);
                assert(q.book==4*u+2*(n-4)*b[4]-3*((n-3)*(n-4)/2)*b[3]);
                for(int j=3;j<=7;j++)r[j]=ref.coeff[j]-r[j];
                assert(r[3]==12*b[3]&&r[4]==16*b[4]);
                assert(r[5]==20*b[5]-60*b[3]);
                assert(r[6]==24*b[6]-240*b[4]);
                assert(r[7]==28*b[7]-560*b[5]+(1512-420*n)*b[3]-168*q.book);
                g++;
            }
            assert(!(input>>sep));
            // Global sign reversal preserves all the equality tests below. The
            // book has odd size, so its negative count is complemented.
            for(int i=0;i<k;i++)for(int j=0;j<i;j++){
                auto &u=A[i],&v=A[j];
                bool H=u.hist==v.hist,B=u.book==v.book,E=u.edgeHist==v.edgeHist,R=u.color==v.color;
                pairs+=mult;
                sameH+=mult*H; sameB+=mult*B; sameE+=mult*E;
                sameHB+=mult*(H&&B);sameHE+=mult*(H&&E);sameRows+=mult*R;
                if(R)assert(H&&E);
                if(!B&&exB.empty())exB=u.label+" "+v.label+" counts "+to_string(u.book)+" "+to_string(v.book);
                if(H&&!B&&exH.empty())exH=u.label+" "+v.label+" counts "+to_string(u.book)+" "+to_string(v.book);
                if(!H)continue;
                auto D=u.deck(n),D2=v.deck(n);
                if(D==D2){
                    sameDeck+=mult;sameBoth+=mult*E;sameEverything+=mult*R;
                    if(R&&exAll.empty())exAll=u.label+" "+v.label;
                }
                for(int a=0;a<n;a++)for(int l=5;l<n;l++)D[a][l]=D2[a][l]=0;
                if(D==D2)sameLocal+=mult;
            }
        }
        assert(pairs==totalPairs[n-8]&&sameH==vertexTies[n-8]);
        cout<<"n="<<n<<" checked="<<g<<" pairs="<<pairs<<" H="<<sameH<<" book="<<sameB
            <<" edge="<<sameE<<" H+book="<<sameHB<<" H+edge="<<sameHE
            <<" local3to5="<<sameLocal<<" deck="<<sameDeck<<" deck+edge="<<sameBoth
            <<" rows="<<sameRows<<" deck+rows="<<sameEverything<<endl;
        if(!exB.empty())cout<<"  different book: "<<exB<<"\n";
        if(!exH.empty())cout<<"  same H but different book: "<<exH<<"\n";
        if(!exAll.empty())cout<<"  deck and rows tied: "<<exAll<<"\n";
    }
    cout<<"PASS"<<endl;
}
