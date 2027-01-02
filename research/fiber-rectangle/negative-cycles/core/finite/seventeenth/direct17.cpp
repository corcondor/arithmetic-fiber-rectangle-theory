// Exact C,W series over Z/1331Z with divide-and-conquer convolutions.
#include <gmpxx.h>
#include <iostream>
#include <cassert>
#include <vector>
using namespace std;
using I=unsigned long long;
using V=vector<I>;
const int M=1331;
V A,J,F,Q,S,D,T,E,G,C,R,U,H,RH,UH;
mpz_class pack(const V& v,int start,int len){
    mpz_class x;
    mpz_import(x.get_mpz_t(),len,-1,sizeof(I),0,0,v.data()+start);
    return x;
}
void push(const V& a,const V& b,V& c,int l,int m,int r){
    // l-1 is a multiple of r-l. All entries are below 1331.
    int d=m-l;
    assert(l==1||l>2*d);
    mpz_class x=pack(a,l,d)*pack(b,1,l==1?d:2*d);
    if(l!=1)x+=pack(b,l,d)*pack(a,1,2*d);
    V z(3*d+1);
    size_t n;
    mpz_export(z.data(),&n,-1,sizeof(I),0,0,x.get_mpz_t());
    assert(n<=z.size());
    for(int j=m;j<r;++j)c[j]+=z[j-l-1];
}
void solve(int l,int r){
    if(r-l>128){
        int m=(l+r)/2;
        solve(l,m);
        push(A,A,Q,l,m,r);
        push(A,F,S,l,m,r);
        push(A,Q,T,l,m,r);
        push(A,D,E,l,m,r);
        push(A,G,C,l,m,r);
        push(T,R,U,l,m,r);push(T,RH,UH,l,m,r);
        solve(m,r);
        return;
    }
    for(int j=l;j<r;++j){
        for(int i=l;i<j;++i){
            auto calc=[&](const V& x,const V& y,V& z){
                z[j]+=x[i]*y[j-i];if(j-i<l)z[j]+=y[i]*x[j-i];
            };
            calc(A,A,Q);calc(A,F,S);calc(A,Q,T);calc(A,D,E);
            calc(A,G,C);calc(T,R,U);calc(T,RH,UH);
        }
        A[j]=S[j-1];
        Q[j]=(Q[j]+2*A[j])%M;
        J[j]=Q[j]*(j+2)%M*666%M;
        F[j]=(M-J[j]*(2*j+1)%M)%M;
        S[j]=(S[j]+F[j]+A[j]*(M-1))%M;
        T[j]=(T[j]+A[j]+Q[j])%M;
        D[j]=(j+1)*J[j]%M;
        E[j]=(E[j]+A[j]+D[j])%M;
        G[j]=(j+1)*E[j]%M;
        C[j]=(C[j]+G[j]+A[j]+M-2*I(j+2)*U[j-1]%M)%M;
        R[j]=(j+1)*C[j]%M;
        U[j]=(U[j]+R[j]+T[j])%M;
        H[j]=(T[j]+UH[j-1])%M;
        RH[j]=(M-2*I(j+1)*(j+2)*H[j]%M)%M;
        UH[j]=(UH[j]+RH[j]+T[j]*(M-4))%M;
    }
}
int main(){
    const int n=23500*11;
    assert(0<n&&n<10000000);
    int N=128;
    while(N+1<n)N*=2;
    for(auto v:{&A,&J,&F,&Q,&S,&D,&T,&E,&G,&C,&R,&U,&H,&RH,&UH}){v->resize(N+1);v->at(0)=1;}
    F[0]=S[0]=M-1;
    RH[0]=UH[0]=M-4;solve(1,N+1);
    cout<<0;
    for(int i=11;i<=n;i+=11)cout<<" "<<C[i-1];
    cout<<endl<<0; for(int i=11;i<=n;i+=11)cout<<" "<<H[i-1];cout<<endl;
}
