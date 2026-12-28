// Three orthogonal rows in K_{4,4b}. Simultaneously count all b<=B.
// Compile as C++17. The sorted multiset and its complement give one class.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
using ll = long long;

struct Slot {
    uint16_t first, second, third;
    bool self;
    void add(int h,bool fixed){
        if(h<=first){
            third=second; second=first; first=h;
        }else if(h<=second){
            third=second; second=h;
        }else if(h<third)third=h;
        if(fixed)self=true;
    }
};
static int maxs(int x,int b){return 3*x*x-8*b*max(0,x-b);}
static ll all4(int b){return ll(b+4)*(b+3)*(b+2)*(b+1)/24;}
static ll fixed4(int b){return ll(b/2+2)*(b/2+1)/2;}
int main(int argc,char**argv){
    const int B=argc>1?atoi(argv[1]):384;
    assert(B>=2 && B<=1024);
    const uint16_t end=B+1;
    bool side=argc>2 && string(argv[2])=="--split";
    vector<ll> flat(B+2),single(B+2),ub(B+2);
    vector<ll> v(B+2),u(B+2),cor(B+2),orbs(B+2),upper(B+2);
    for(int X=0;X<=2*B;X++){
        int m0=(4*X-X*X)&7;
        int maxr=maxs(X,B);
        assert((maxr-m0)%8==0);
        vector<Slot> cells(1+(maxr-m0)/8,{end,end,end,false});
        for(int i=max(0,X-3*B);4*i<=X;i++)
        for(int j=max(i,X-i-2*B);i+3*j<=X;j++){
            int C=4*(i*i+j*j)-X*X;
            for(int k=max(j,X-i-j-B),l=X-i-j-k;k<=l;k++,l--){
                int s=C+4*(k*k+l*l);
                int h=max((X+1)/2,l);
                assert(h<=B && s>=m0 && s<=maxr && (s&7)==m0);
                bool self=2*h==X && i+l==h;
                cells[(s-m0)>>3].add(h,self);
                if(2*h==X && i+l>h)orbs[h+1]++;
                else orbs[h]++;
            }
        }
        // Every representable radius appears for all larger b. Its second
        // appearance ends uniqueness, except at X=2b for a complement pair.
        int low=(X+1)/2;
        for(int s=m0;s<=maxr;s+=8){
            Slot d=cells[(s-m0)>>3];
            if(d.first<=B){
                if(X<=B){
                    assert(d.first<=X && (d.second<=X || d.second>B));
                    flat[X]++;
                    single[X]+=d.second>B;
                }
                v[d.first]++;
                u[d.first]++;
                u[d.second]--;
                if(2*d.first==X && d.first==d.second && d.second<d.third && !d.self)
                    cor[d.first]++;
            }
            bool ok=true;
            if(!(X%2) && s){
                int t=s/4;
                while(t%4==0)t/=4;
                ok=t%8!=7;
            }
            if(!ok)assert(d.first>B);
            if(ok){
                while(low<=B && maxs(X,low)<s)low++;
                assert(low<=B && low<=d.first);
                if(X<=B)ub[X]++;
                upper[low]++;
            }
        }
    }
    cout<<"n b I V unique eligible";
    if(side)cout<<" V1 J1 E1 V2 J2 E2";
    cout<<endl;
    for(int b=1;b<=B;b++){
        v[b]+=v[b-1];u[b]+=u[b-1];orbs[b]+=orbs[b-1];upper[b]+=upper[b-1];
        flat[b]+=flat[b-1]; single[b]+=single[b-1]; ub[b]+=ub[b-1];
        assert(flat[b]<=v[b] && single[b]<=u[b]+cor[b]);
        assert(ub[b]>=flat[b] && upper[b]-ub[b]>=v[b]-flat[b]);
        ll I=(all4(b)+fixed4(b))/2;
        assert(I==orbs[b]);
        assert(v[b]<=upper[b] && v[b]<=I && v[b]>=u[b]+cor[b]);
        assert(I>=2*v[b]-u[b]-cor[b]);
        if(b>1)cout<<4*b<<" "<<b<<" "<<I<<" "<<v[b]<<" "<<u[b]+cor[b]<<" "<<upper[b];
        if(b>1 && side)
            cout<<" "<<flat[b]<<" "<<single[b]<<" "<<ub[b]
                <<" "<<v[b]-flat[b]<<" "<<u[b]+cor[b]-single[b]<<" "<<upper[b]-ub[b];
        if(b>1)cout<<endl;
    }
}
