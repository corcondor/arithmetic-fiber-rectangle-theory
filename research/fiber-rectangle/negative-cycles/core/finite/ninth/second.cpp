// Independent coefficient recurrence for r=s*a(s^2) at u=1/s.
#include <cassert>
#include <vector>
#include <iostream>
#include <cstdint>
#ifdef NDEBUG
#error Enable assertions
#endif
using I=std::int64_t;
int main(){
    int p, gamma, k, h, delta, epsilon;
    int count=0;
    while(std::cin>>p>>gamma>>k>>h>>delta>>epsilon){
        assert(5<=p && p<25000 && (k==1||k==2));
        int n=k*p;
        std::vector<int> a(n+1),rev(n+1);
        a[0]=rev[n]=1;
        for(int j=1;j<=n;j++){
            I z=0;
            for(int i=1;i<=(j-1)/2;i++) z+=a[i]*rev[n-j+i];
            z*=2;
            if(!(j&1)) z+=a[j/2]*a[j/2];
            z+=I(j)*(2*j-1)*a[j-1];
            a[j]=rev[n-j]=(p-z%p)%p;
        }
        assert(4*(a[p]+1)%p==gamma);
        assert((a[n]-a[k]+p)%p==delta);
        if(k==2)std::cout<<"exception "<<p<<" a[p] "<<a[p]<<" a[2p] "<<a[2*p]<<" delta "<<delta<<"\n";
        count++;
    }
    assert(std::cin.eof() && count==2760);
    std::cout<<"Hamiltonian recurrence matches "<<count<<" primes\n";
}
