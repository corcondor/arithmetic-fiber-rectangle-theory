// Shared readers for separation.cpp and shortlist.cpp. Use a single translation unit.
#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
using I = long long;
constexpr int M=13, D=16;
using Row = array<I,M>;
using Mat = array<Row,M>;
const I pairs_known[] = {11,22,599,2608,39068,463808};
const I T_ties[] = {2,6,189,1536,19613,323620};
struct Link { int x,l; };
struct Pattern {
    int deg,n,b;
    vector<vector<Link>> next;
    string id;
};
vector<Pattern> dataset;
int cutoff=0;

void read_patterns(const string& file){
    ifstream f(file);
    assert(f);
    int d,n,b,count;
    while(f>>d>>n>>b>>count){
        assert(d>=3&&d<=D&&d>=cutoff&&n<=d&&b>=1&&b<=n);
        cutoff=d;
        Pattern p{d,n,b,vector<vector<Link>>(b),""};
        int sum=0;
        for(int k=0;k<count;k++){
            int i,j,t;
            f>>i>>j>>t;
            assert(f&&i>=0&&i<=j&&j<b&&t>=1&&t<=d);
            p.next[j].push_back({i,t});
            p.id+=to_string(i)+":"+to_string(j)+":"+to_string(t)+",";
            sum+=t;
        }
        assert(sum==d&&n==b+d-count);
        dataset.push_back(p);
    }
    assert(f.eof()&&cutoff>=8);
}

struct Graph{
    int n,last;
    string label;
    array<Mat,D+1> P;
    I T=0,U=0,R=0;
    Graph(int n, uint64_t z, int hi): n(n),last(1){
        label=to_string(z)+(n==13?","+to_string(hi):"");
        for(int i=0;i<n;i++){
            P[1][i][i]=0;
            for(int j=0;j<i;j++){
                int bit=0;
                if(j>0){
                    if(i==12) bit=(hi>>j)&1;
                    else {bit=z&1;z>>=1;}
                }
                P[1][i][j]=P[1][j][i]=1-2*bit;
            }
        }
        assert(z==0);
        extend(5);
        for(int i=0;i<n;i++){
            I t=(I(n-1)*(n-2)-P[3][i][i])/4;
            I w=(I(n-1)*(n-2)*(n-3)/2-(P[4][i][i]-(n-1)*(2*n-3))/2)/2;
            T+=t*t;
            U+=w*w;
            R+=t*w;
        }
    }
    void extend(int d){
        // Integer symmetry. If H has h vertices, |hom(H)| <= n^h <= 13^16.
        while(last<d){
            Mat &out=P[last+1];
            const Mat &prev=P[last];
            for(int i=0;i<n;i++){
                for(int j=0;j<=i;j++){
                    I a=0;
                    for(int k=0;k<n;k++) a+=P[1][i][k]*prev[j][k];
                    out[i][j]=out[j][i]=a;
                }
            }
            last++;
        }
    }
    template<int h> I calc(const Pattern& p, int* image) const {
        I sum=0;
        for(int j=0;j<n;j++){
            image[h]=j;
            I weight=1;
            for(const Link &e:p.next[h])weight*=P[e.l][j][image[e.x]];
            if(!weight)continue;
            if(h+1==p.b)sum+=weight;
            else {
                if constexpr(h<D/2-1)sum+=weight*calc<h+1>(p,image);
                else assert(false);
            }
        }
        return sum;
    }
    I hom(const Pattern& p){
        extend(p.deg);
        int image[D]{};
        return calc<0>(p,image);
    }
};

template<class Bucket, class Finish>
void read_buckets(const string& directory, Bucket bucket, Finish finish){
    for(int n=8;n<=13;n++){
        string name=directory+"/collisions_"+to_string(n)+(n==12?"_0_110":n==13?"_0_143":"")+".txt";
        ifstream f(name);
        assert(f);
        int checked=0;
        I pairs=0;
        string line;
        while(getline(f,line)){
            if(line.empty())continue;
            istringstream input(line);
            int k;string sep;
            I count[M+1]{};
            input>>k;
            assert(input&&k>=2);
            if(n!=13){input>>sep;assert(sep=="NCV");}
            for(int j=3;j<=n;j++) input>>count[j];
            if(n!=13){input>>sep;assert(sep=="classes");}
            if(n>=12)assert(12*count[3]<=n*(n-1)*(n-2));
            int mult=(n>=12&&12*count[3]<n*(n-1)*(n-2))?2:1;
            vector<Graph> graphs;
            graphs.reserve(k);
            for(int h=0;h<k;h++){
                uint64_t z;
                int top=0;
                input>>z;
                if(n==13){
                    char comma;
                    input>>comma>>top;
                    assert(comma==','&&top>=0&&top<4096&&!(top&1));
                }
                assert(input);
                graphs.emplace_back(n,z,top);
                checked++;
            }
            assert(!(input>>sep));
            bucket(n,graphs,mult);
            pairs+=I(mult)*k*(k-1)/2;
        }
        assert(pairs==pairs_known[n-8]);
        finish(n,checked,pairs);
    }
}
