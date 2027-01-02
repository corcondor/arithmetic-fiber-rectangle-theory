/* Exact integer certificates for L_n=ad_A^{n-1} B.
 * C++17. Upper limit 1500, for an explicit no-overflow bound.
 * Run: c++ -O3 -std=c++17 certify.cpp -o certify
 *      ./certify 1500 > classes.txt
 */
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using ll = long long;

bool prime(int p){
    if (p<2) return false;
    for (int d=2; d*d<=p; ++d) if (p%d==0) return false;
    return true;
}

vector<int> compute(int p,int order){
    assert(5<=p && prime(p) && p<=1500 && order<=2*p);
    vector<vector<int>> C(order);
    C[0]={1};
    for(int i=1; i<order; ++i){
        C[i].resize(i+1);
        C[i][0]=C[i][i]=1;
        for(int j=1;j<i;j++) C[i][j]=(C[i-1][j-1]+C[i-1][j])%p;
    }
    // g recurrence. Each summand is < p^4 and there are <2p terms.
    vector<ll> g={0,1};
    for(int i=2;i<=order;i++){
        ll v=0;
        for(int j=1;j<i;j++) {
            int q=(j*(i-j)+2*(2*j-i)*(2*j-i))%p;
            v+=C[i-2][j-1]*g[j]*g[i-j]*q;
        }
        g.push_back((p-((v%p)*2*i)%p)%p);
    }
    vector<ll> h(order), b(order), sq(order+1);
    for(ll i=1;i<=order;i++) {
        sq[i]=i*i%p;
        h[i-1]=sq[i]*sq[i]*g[i]%p;
    }
    // Absorb 4 and the g factor into each Pascal entry.
    for(int i=0;i<order-1;i++) for(int j=0;j<=i;j++)
        C[i][j]=C[i][j]*4*g[i-j+1]%p;
    vector<ll> hz(order);
    vector<int> answer(1);
    for(int n=1;n<=order;n++){
        answer.push_back(h[0]);
        for(int j=0;j<order-n;j++) hz[j]=h[j]*(j+n)%p;
        for(int k=0;k<order-n;++k){
            // Each summand <3p^3. u-sq is positive and correct modulo p.
            ll s=h[k+1],u=2*sq[n+k+1]+p;
            const int* c=C[k].data();
            for(int j=0;j<=k;j++)
                s+=c[j]*hz[j]*(u-sq[k-j+1]);
            b[k]=s%p;
        }
        h.swap(b);
    }
    return answer;
}

int main(int argc,char** argv){
    int stop=argc>1?atoi(argv[1]):1500;
    if(stop>1500 || stop<5) return 1;
    for(int p=5;p<=stop;p++) if(prime(p)){
        auto v=compute(p,2*p-1);
        cout<<p<<" 0";
        for(int i=1;i<p;i++){
            if(v[i+p]==0) cout<<" "<<i;
            if(!v[i]) assert(!v[i+p]);
        }
        cout<<endl;
    }
}
