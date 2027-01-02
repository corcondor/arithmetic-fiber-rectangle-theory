// Exhaustive search among the connected patterns of degrees 11 and 12
// with at most two retained vertices. Homomorphisms allow vertex collisions.
// g++ -std=c++17 -O3 shortlist.cpp -o shortlist
// ./shortlist ../atlas/results
#include "invariants.hpp"
#include <map>
#include <limits>
using Mask=uint64_t;
struct RowMask {Mask bits; int mult;};
vector<int> which;
map<Mask,int> aggregated;
vector<array<I,64>> tmp;
array<I,8> best;
array<Mask,8> selected;
array<int,8> visited;

// For a prefix, the rows still tied contain its every bit. When a prefix
// has no ties we may stop extending it. Compute exact scores through the
// first size which gives a complete separator.
void survey(const vector<RowMask>& rows, int start, int size, Mask prefix, int goal){
    for(int i=start;i<=(int)which.size()-(goal-size);i++){
        Mask bit=Mask(1)<<i;
        int score=0;
        vector<RowMask> child;
        for(auto v:rows)if(v.bits&bit){
            if(size+1<goal)child.push_back(v);
            score+=v.mult;
        }
        if(size+1==goal){
            visited[goal]++;
            if(score<best[goal]){
                best[goal]=score;selected[goal]=prefix|bit;
            }
        }else survey(child,i+1,size+1,prefix|bit,goal);
        if(best[goal]==0)return;
    }
}
void analyze(){
    vector<RowMask> rows;
    for(auto entry:aggregated)rows.push_back({entry.first,entry.second});
    cout<<"different nonempty tie masks "<<rows.size()<<endl;
    for(int size=1;size<=6;size++){
        best[size]=numeric_limits<I>::max();
        survey(rows,0,0,0,size);
        cout<<"size "<<size<<" best "<<best[size]<<" tried "<<visited[size]<<" rows";
        for(int i=0;i<(int)which.size();i++)if(selected[size]>>i&1)cout<<" "<<which[i]+1;
        cout<<endl;
        if(!best[size]){
            for(int i=0;i<(int)which.size();i++)if(selected[size]>>i&1)
                cout<<which[i]+1<<" "<<dataset[which[i]].id<<endl;
            return;
        }
    }
    assert(false);
}
int main(int argc,char**argv){
    assert(argc==2);
    read_patterns("patterns.dat");
    for(int i=0;i<(int)dataset.size();i++)
        if(dataset[i].b<=2&&dataset[i].deg>=11&&dataset[i].deg<=12)which.push_back(i);
    assert(which.size()==62);
    cout<<"candidates "<<which.size()<<" (1-based line numbers in patterns.dat)"<<endl;
    read_buckets(argv[1],[](int n,vector<Graph>&graphs,int mult){
        int k=(int)graphs.size();
        tmp.resize(k);
        for(int i=0;i<k;i++){
            auto &a=graphs[i];a.extend(12);
            for(int z=0;z<(int)which.size();z++){
                const auto &p=dataset[which[z]];I value=0;
                if(p.b==1){
                    for(int u=0;u<n;u++){
                        I x=1;for(auto &e:p.next[0])x*=a.P[e.l][u][u];
                        value+=x;
                    }
                }else{
                    for(int u=0;u<n;u++){
                        I w=1;for(auto &e:p.next[0])w*=a.P[e.l][u][u];
                        for(int v=0;v<n;v++){
                            I x=w;for(auto &e:p.next[1])x*=a.P[e.l][v][e.x?v:u];
                            value+=x;
                        }
                    }
                }
                tmp[i][z]=value;
            }
        }
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            uint64_t bits=0;
            for(int z=0;z<(int)which.size();z++)if(tmp[i][z]==tmp[j][z])bits|=uint64_t(1)<<z;
            if(bits)aggregated[bits]+=mult;
        }
    },[](int n,int reps,I pairs){
        cout<<"n "<<n<<" representatives "<<reps<<" pairs "<<pairs<<endl;
    });
    analyze();
    cout<<"PASS"<<endl;
}
