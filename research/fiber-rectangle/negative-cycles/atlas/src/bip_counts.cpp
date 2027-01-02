// Exact class/vector counts for K(3,n) and K(4,n), n larger than the row count.
// Standard C++17, assertions enabled. No external libraries.
#include "class4.hpp"
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
void checkFour(int n,bool projected=false){
    vector<Key> v;

    for(int Y=0;2*Y<=n;Y++){
        int X=n-Y,h=X-Y;
        auto xs=parts(X),ys=parts(Y);
        for(const auto &a:xs)for(const auto &b:ys){
            if(X==Y && a.x<b.x)continue;
            auto u=b.v;
            Pattern seen[6];int k=0;
            do{
                Pattern p=canon(a.v,u);
                if(a.x==b.x)p=min(p,canon(u,a.v));
                if(find(seen,seen+k,p)!=seen+k)continue;
                seen[k++]=p;
                int r=a.v[0]-u[0]-h,s=a.v[1]-u[1]-h,t=a.v[2]-u[2]-h;
                int W=r*s+s*t+r*t;
                v.push_back({a.a+b.a,a.b+b.b,W});
            }while(prev_permutation(u.begin(),u.end()));
        }
    }
    sort(v.begin(),v.end());
    if(projected){
        cout<<n<<' '<<v.size();
        for(int length=1;length<=3;length++){
            int total=0,alone=0,big=0;
            L energy=0;
            for(int i=0,j;i<int(v.size());i=j){
                j=i+1;
                while(j<int(v.size())&&equal(v[i].begin(),v[i].begin()+length,v[j].begin()))j++;
                total++;big=max(big,j-i);alone+=(j==i+1);
                energy+=L(j-i)*(j-i);
            }
            assert(energy*total>=L(v.size())*v.size());
            cout<<' '<<total<<' '<<alone<<' '<<big<<' '<<energy;
        }
        cout<<endl;return;
    }
    int big=0,uniq=0,all=0,zero=0;
    for(int i=0,j;i<int(v.size());i=j){
        j=i+1;while(j<int(v.size())&&v[j]==v[i])j++;
        all++;if(j==i+1)uniq++;else if(v[i][1]==0)zero+=j-i-1;
        big=max(big,j-i);
    }
    cout<<4<<" "<<n<<" "<<v.size()<<" "<<all<<" "<<big<<" "<<uniq<<" "<<zero<<endl;
}
void checkThree(int n){
    auto w=parts(n);
    vector<pair<int,int>> v;
    for(auto &p:w)v.emplace_back(p.a,p.b);
    sort(v.begin(),v.end());
    int all=0,uniq=0,big=0,zero=0;
    for(int i=0,j;i<int(v.size());i=j){
        j=i+1;while(j<int(v.size())&&v[j]==v[i])j++;
        all++;if(j==i+1)uniq++;else if(v[i].second==0)zero+=j-i-1;
        big=max(big,j-i);
    }
    cout<<3<<" "<<n<<" "<<v.size()<<" "<<all<<" "<<big<<" "<<uniq<<" "<<zero<<endl;
}
int main(int argc,char**argv){
    if(argc>1){
        assert(string(argv[1])=="--project");
        cout<<"n I V4 single4 max4 energy4 V46 single46 max46 energy46 V468 single468 max468 energy468"<<endl;
        for(int n=5;n<=40;n++)checkFour(n,true);
        for(int n:{44,45,48,49,56,57,60,61})checkFour(n,true);
        return 0;
    }
    cout<<"m n I V M singleton_vectors deficit_at_product_zero"<<endl;
    for(int n=4;n<=100;n++)checkThree(n);
    for(int n:{128,129,192,193,256,257,384,385})checkThree(n);
    for(int n=5;n<=40;n++)checkFour(n);
    for(int n:{44,45,48,49,56,57,60,61})checkFour(n);
}
