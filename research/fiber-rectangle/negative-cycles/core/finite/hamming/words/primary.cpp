// Independent primary-branch computation of the Laurent residue R(0) and R'(0).
// g++ -O3 -std=c++17 primary.cpp -lgmpxx -lgmp -o primary
// ./primary 2051
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <gmpxx.h>
using Z=mpz_class;
using Sequence=std::vector<Z>;
void addprod(Z& out,const Z& a,const Z& b) {
    mpz_addmul(out.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
}
std::pair<Z,Z> project(int N) {
    const int E=2*((N+1)/2)+2, D=E+2*N-4, nmax=D+1;
    const Z mask=(Z(1)<<N)-1;
    Sequence w(nmax+3),f(nmax+3),sq(nmax+3),cu(nmax+3),u(nmax+3),ddu(nmax+3),q(D+1),q1(D+1),u1(nmax+3),ddu1(nmax+3),f1(nmax+3);
    // V = W W', f=(1−2x d/dx)V. W=x+Wf.
    w[1]=1;
    for(int n=1;n<=nmax;++n) {
        for(int i=1;i<n;++i) addprod(w[n],w[i],f[n-i]);
        w[n]&=mask;
        // Symmetric square of representatives. Compute V_n before reducing sq.
        for(int i=1;i<=n/2;++i) addprod(sq[n+1],w[i],w[n+1-i]);
        sq[n+1]*=2;
        if(n&1) addprod(sq[n+1],w[(n+1)/2],w[(n+1)/2]);
        Z v=((n+1)*sq[n+1])>>1;
        f[n]=((1-2*n)*v)&mask;
        sq[n+1]&=mask;
        for(int i=1;i<=n;++i) addprod(cu[n+2],w[i],sq[n+2-i]);
        cu[n+2]&=mask;

        // U=W^3/x^2−2W^3 U''.
        u[n]=cu[n+2];
        for(int i=2;i<n;++i) addprod(u[n],cu[n+2-i],ddu[i]);
        u[n]&=mask;
        ddu[n]=(-2L*n*(n-1)*u[n])&mask;
        // First parameter variation. Same linear solver, new source.
        f1[n]=((6*n-4)*u[n])&mask;
        for(int i=1;i<n;++i)
            addprod(u1[n],cu[n+2-i],f1[i]);
        u1[n]&=mask;
        ddu1[n]=(-2L*n*(n-1)*u1[n])&mask;
        f1[n]=(f1[n]+ddu1[n])&mask;
        // Q=−(1−2z)(1−z)^E U(z(1−z))/z.
        // A complete term through degree D is divisible by (1-z)^(n+E).
        // It contributes zero at order E about z=1, so skip such terms.
        if (2*n+E<=D) continue;
        Z a=1;
        for(int i=0;i<=n+E && i+n-1<=D;++i) {
            if(i&1) mpz_addmul(q[n+i-1].get_mpz_t(),u[n].get_mpz_t(),a.get_mpz_t());
            else mpz_submul(q[n+i-1].get_mpz_t(),u[n].get_mpz_t(),a.get_mpz_t());
            if(i&1) addprod(q1[n+i-1],u1[n],a);
            else mpz_submul(q1[n+i-1].get_mpz_t(),u1[n].get_mpz_t(),a.get_mpz_t());
            a*=n+E-i;
            mpz_divexact_ui(a.get_mpz_t(),a.get_mpz_t(),i+1);
        }
    }
    for(int i=D;i>0;--i) q[i]-=2*q[i-1];
    for(int i=D;i>0;--i) q1[i]-=2*q1[i-1];
    Z s=0,s1=0,a=1;
    for(int i=E;i<=D;++i) {
        q[i]&=mask;
        addprod(s,q[i],a);q1[i]&=mask;addprod(s1,q1[i],a);
        a*=i+1;
        mpz_divexact_ui(a.get_mpz_t(),a.get_mpz_t(),i+1-E);
    }
    return {s&mask,s1&mask};
}
int main(int argc,char**argv) {
    const int n=argc>1 ? atoi(argv[1]) : 128;
    if(n<4 || n>16384) return 1;
    auto [R,R1]=project(n);
    std::cout<<"R1 mod 2^"<<n<<" = 0x"<< R1.get_str(16)<<"\n";
    if(n>=16) assert((R&65535)==33940);
    std::cout<<"R(0) mod 2^"<<n<<" = 0x"<< R.get_str(16)<<"\n";
}
