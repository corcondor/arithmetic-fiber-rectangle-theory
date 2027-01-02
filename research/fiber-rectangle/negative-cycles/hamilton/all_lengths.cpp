// Exhaust all labelled switching classes of K_n by one integer Walsh transform.
// g++ -O3 -std=c++17 all_lengths.cpp -o all_lengths
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
int main(){
    for(int n=3;n<=8;n++)for(int ell=3;ell<=n;ell++){
        int r=(n-1)*(n-2)/2, N=1<<r;
        vector<int> F(N);
        int h=0;
        auto bit=[](int u,int v){if(u>v)swap(u,v);if(!u)return 0;
            return 1<<((v-2)*(v-1)/2+u-1);};
        auto visit=[&](auto&& rec,int low,int head,int v,int used,int length,int x)->void {
            if(length==ell){if(head<v){F[x^bit(low,v)]++;h++;}return;}
            for(int u=low+1;u<n;u++)if(!(used>>u&1))
                rec(rec,low,head,u,used|(1<<u),length+1,x^bit(u,v));
        };
        for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)
            visit(visit,a,b,b,(1<<a)|(1<<b),2,bit(a,b));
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
        assert(count[0]==2);
        if(n>=7)assert(next(count.begin())->first==2*ell*h/(n*(n-1))&&next(count.begin())->second==n*(n-1));
        cout<<"n="<<n<<" length="<<ell<<" cycles="<<h<<" switching classes="<<N<<" size for a single edge="<<2*ell*h/(n*(n-1))
            <<" minority:frequency:first mask";
        int a=0;for(auto [t,c]:count)if(++a<=5)cout<<" "<<t<<":"<<c<<":"<<ex[t];
        cout<<endl;
    }
    cout<<"PASS"<<endl;
}
