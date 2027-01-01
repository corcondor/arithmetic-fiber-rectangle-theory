// Exterior Laurent solution in u=W. GMP C++17, integer arithmetic only.
// g++ -O3 -std=c++17 exterior.cpp -lgmpxx -lgmp -o exterior
#include <gmpxx.h>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>
using Z=mpz_class;
using V=std::vector<Z>;
int N, L;
Z cut(Z x){mpz_fdiv_r_2exp(x.get_mpz_t(),x.get_mpz_t(),N);return x;}
void ck(bool t){if(!t)throw std::runtime_error("certificate failed");}
void add(Z &x,const Z &a,const Z& b){
    mpz_addmul(x.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
}
Z dot(const V &a,const V &b,int n,int lo=0){
    Z x=0;
    for(int i=lo;i<=n;++i)add(x,a[i],b[n-i]);
    return x;
}
struct Window{
    V c;
    Window():c(2*L+1){}
    Z &operator[](int j){return c.at(j+L);}
};
int main(int argc,char **argv){
    int bits=argc>1?std::stoi(argv[1]):2048;
    ck(bits>=13 && bits<=32768);
    N=bits+3;L=(4*N+2)/3+6;
    const Z M=Z(1)<<N;
    V a(L+1),v(L+1),p(L+1),vp(L+1),h(L+1);
    // p=dx/du, v=du/dx, x=u(1-ua). h=v*(v+delta v).
    for(int j=0;j<=L;j++){
        if(!j)p[0]=v[0]=1;
        else{
            p[j]=cut(-(j+1)*a[j-1]);
            v[j]=cut(-dot(p,v,j,1));
        }
        vp[j]=cut((j+1)*v[j]);
        h[j]=cut(dot(v,vp,j));
        a[j]=cut(v[j]-2*h[j]+2*dot(a,h,j-1));
        for(const auto *r:{&a,&v,&p})
            ck(mpz_divisible_2exp_p((*r)[j].get_mpz_t(),(3*j+3)/4));
    }
    // Hensel lift of the unique odd root of E=1-ua.
    Z alpha=1;
    for(int n=1;n<N;n*=2){
        Z e=0,d=0,di;
        for(int i=L;i>=0;i--){
            e=cut(e*alpha+a[i]);d=cut(d*alpha+p[i]);
        }
        e=cut(1-alpha*e);
        Z ep=cut(d-e);
        ck(mpz_invert(di.get_mpz_t(),ep.get_mpz_t(),M.get_mpz_t()));
        alpha=cut(alpha-alpha*e*di);
    }
    Z r;
    ck(mpz_invert(r.get_mpz_t(),alpha.get_mpz_t(),M.get_mpz_t()));
    V B(L+1),J(L+1);
    B[0]=J[0]=1;
    for(int j=1;j<=L;j++){
        J[j]=cut(r*J[j-1]-a[j-1]);
        B[j]=cut(-dot(J,B,j,1));
        for(const Z *q:{&J[j],&B[j]})ck(mpz_divisible_2exp_p(q->get_mpz_t(),(3*j+3)/4));
    }
    ck(!J[L] && !a[L] && !B[L]);
    Window A;
    for(int j=L;j>-L;j--)A[j-1]=cut(alpha*(A[j]-(j>=0?B[j]:Z(0))));
    // zeta=U/v. dy[j] stores [u^(j-1)]v dU/du.
    auto solve=[&](Window &F){
        Window U, zeta, dy;
        Z res=0;
        for(int j=-L;j<=L;j++){
            zeta[j]=F[j];
            if(j>-L)zeta[j]=cut(F[j]+2*(2-j)*dy[j-1]);
            Z b=zeta[j];
            int imax=std::min(L,j+L);
            for(int i=1;i<=imax;i++)mpz_submul(b.get_mpz_t(),p[i].get_mpz_t(),U[j-i].get_mpz_t());
            U[j]=cut(b);b=j*U[j];
            for(int i=1;i<=imax;i++)mpz_submul(b.get_mpz_t(),p[i].get_mpz_t(),dy[j-i].get_mpz_t());
            dy[j]=cut(b);
            add(res,A[-j],zeta[j]);
        }
        return std::make_pair(cut(res),std::move(U));
    };
    Window F;
    F[-L]=(2+L)*cut(alpha*A[-L]);
    for(int j=1-L;j<=L;j++)F[j]=cut((2-j)*A[j-1]);
    auto [R,U]=solve(F);
    for(int j=-L;j<=L;j++){
        Z a0=0,a1=0;
        for(int i=std::max(-L,j-1-L);i<=std::min(L,j-1+L);i++){
            Z tmp=U[i]*A[j-1-i];
            a0+=tmp;a1+=i*tmp;
        }
        F[j]=cut((4*j-8)*a0+2*a1);
    }
    auto [R1,U1]=solve(F);
    ck((R%65536)==33940 && (R1%256)==64);
    Z g=1;
    for(int i=2;i<bits;i++){
        Z x=R*g*g-20;
        if(mpz_tstbit(x.get_mpz_t(),i+3))g+=Z(1)<<i;
    }
    ck(cut(R*g*g-20)==0 && g%4==1);
    std::cout<<"{\n  \"precision\": "<<bits<<",\n  \"R\": "<<R<<",\n  \"R1\": "<<R1<<",\n  \"g\": "<<g<<"\n}\n";
}
