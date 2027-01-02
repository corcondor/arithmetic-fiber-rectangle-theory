// Exhaust all labelled switching classes of K_n by one integer Walsh transform.
// g++ -O3 -std=c++17 extremal.cpp -o extremal
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
int main(){
    for(int n=3;n<=8;n++){
        int r=(n-1)*(n-2)/2, N=1<<r;
        vector<int> F(N),p(n-1);iota(p.begin(),p.end(),1);
        int h=0;
        do{
            if(p.front()>=p.back())continue;
            int x=0;
            for(int i=0;i<n-2;i++){
                int u=min(p[i],p[i+1]),v=max(p[i],p[i+1]);
                x|=1<<((v-2)*(v-1)/2+u-1);
            }
            F[x]++;h++;
        }while(next_permutation(p.begin(),p.end()));
        for(int s=1;s<N;s*=2)for(int i=0;i<N;i+=s*2)for(int j=i;j<i+s;j++){
            int a=F[j],b=F[j+s];F[j]=a+b;F[j+s]=a-b;
        }
        map<int,long long> count;
        map<int,int> ex;
        long long second=0;
        for(int i=0;i<N;i++){
            int k=(h-abs(F[i]))/2;
            count[k]++;
            ex.emplace(k,i);
            second+=1LL*F[i]*F[i];
        }
        assert(second==1LL*N*h);
        cout<<"n="<<n<<" tours="<<h<<" switching classes="<<N<<" size for a single edge="<<2*h/(n-1)
            <<" minority:frequency:first mask";
        int a=0;for(auto [t,c]:count)if(++a<=9)cout<<" "<<t<<":"<<c<<":"<<ex[t];
        cout<<endl;
    }
    cout<<"PASS"<<endl;
}
