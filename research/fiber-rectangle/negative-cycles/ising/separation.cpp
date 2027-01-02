// Joint comparison of all switching- and permutation-invariant polynomials
// through a specified degree, on the published NCV collision tables.
// g++ -std=c++17 -O3 separation.cpp -o separation
// ./separation ../atlas/results
#include "invariants.hpp"

int main(int argc,char**argv){
    assert(argc==2||argc==3);
    read_patterns(argc==3?argv[2]:"patterns.dat");
    cout<<"connected types "<<dataset.size()<<" max degree "<<cutoff<<endl;
    I T=0,U=0,R=0,TRU=0;
    I first[D+2]{};
    string example[D+2],hit[D+2];
    read_buckets(argv[1],[&](int n,vector<Graph>&graphs,int mult){
        int k=(int)graphs.size();
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            auto &a=graphs[i], &b=graphs[j];
            int d=cutoff+1;
            string id;
            // Noninjective tests suffice jointly after grouping by the
            // kernel of the map. Patterns larger than n are not needed.
            for(const auto &p:dataset){
                if(p.n>n)continue;
                I x=a.hom(p), y=b.hom(p);
                if(x!=y){
                    d=p.deg;
                    if(example[d].empty())id=p.id+" hom "+to_string(x)+" "+to_string(y);
                    break;
                }
            }
            assert(d>=6);
            assert((d>6)==(a.T==b.T));
            if(d>7)assert(a.R==b.R);
            if(d>8)assert(a.U==b.U);
            T+=mult*(a.T==b.T);
            R+=mult*(a.R==b.R);
            U+=mult*(a.U==b.U);
            TRU+=mult*(a.T==b.T&&a.R==b.R&&a.U==b.U);
            first[d]+=mult;
            if(example[d].empty()){
                example[d]=a.label+" "+b.label;
                hit[d]=id;
            }
        }
    },[&](int n,int checked,I pairs){
        assert(T==T_ties[n-8]);
        cout<<"n "<<n<<" representatives read "<<checked<<" pairs "<<pairs
            <<" tied T "<<T<<" R "<<R<<" U "<<U<<" joint "<<TRU<<endl;
        I left=pairs;
        for(int d=6;d<=cutoff+1;d++){
            left-=first[d];
            if(first[d])cout<<"  "<<(d>cutoff?"unresolved":"first "+to_string(d))
                <<" count "<<first[d]<<" remaining "<<left<<" witness "<<example[d]
                <<(hit[d].empty()?"":" via "+hit[d])<<endl;
        }
        assert(left==0);
        T=U=R=TRU=0;
        for(int d=0;d<=D+1;d++){first[d]=0;example[d].clear();hit[d].clear();}
    });
    cout<<"PASS"<<endl;
}
