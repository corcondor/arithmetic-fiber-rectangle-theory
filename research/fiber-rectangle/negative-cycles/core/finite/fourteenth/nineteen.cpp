// Exact certificates in characteristic 19. Compile in the same checkout.
// Reuse the integer polynomial arithmetic from the preceding joint proof.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main previous_unused_main
#include "../twelfth/states.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

#include <gmpxx.h>
Poly multiply19(const Poly&a,const Poly&b){
    int h=a.h+b.h-1, d=a.d+b.d-1;
    assert(1LL*min(a.h,b.h)*min(a.d,b.d)*18*18<(1LL<<32));
    auto pack=[&](const Poly &x){
        vector<uint32_t> v(size_t(d)*x.h);
        for(int i=0;i<x.h;i++)for(int j=0;j<x.d;j++){
            assert(0<=x[i][j]&&x[i][j]<19);
            v[i*d+j]=x[i][j];
        }
        mpz_class z;
        mpz_import(z.get_mpz_t(),v.size(),-1,4,0,0,v.data());
        return z;
    };
    mpz_class C=pack(a)*pack(b);
    assert(mpz_sizeinbase(C.get_mpz_t(),2)<=size_t(32)*h*d);
    vector<uint32_t> v(size_t(h)*d);
    mpz_export(v.data(),nullptr,-1,4,0,0,C.get_mpz_t());
    Poly c(h,d);
    for(int i=0;i<h;i++)for(int j=0;j<d;j++)c[i][j]=v[i*d+j]%19;
    return c;
}

Poly input19(istream &in,int h,int d){
    Poly a(h,d);
    for(auto &r:a.a){
        string s;
        in>>s;
        assert(in&&int(s.size())==d);
        for(int j=0;j<d;j++){
            auto x=string("0123456789ABCDEFGHI").find(s[j]);
            assert(x<19);
            r[j]=int(x);
        }
    }
    return a;
}

void check19(istream &in,const Poly &P,int t){
    int h=P.h,d=P.d-1;
    Poly q=input19(in,h,d),Q(p*h,d),R(p*h,d),S(p*h,d);
    for(int i=0;i<h;i++)Q[p*i]=q[i];
    for(Poly* a:{&R,&S})for(int j=0;j<p;j++){
        Poly u=input19(in,h,d);
        for(int i=0;i<h;i++)(*a)[p*i+j]=u[i];
    }
    assert(Q[0][0] && !R[0][0] && R[1][0]==Q[0][0] && !S[0][0]);
    Poly S0=S,T=S;
    for(int i=0;i<S.h;i++)for(int j=0;j<d;j++){
        if(i%p) S0[i][j]=0;
        T[i][j]=mod(-2*(i+t)*(i+2*t+1)*S[i][j]);
    }
    divisible(add(S0,Q.shift(0,1),-1),P);
    Poly rr=multiply19(R,R.dx()),q2=multiply19(Q,Q);
    divisible(add(multiply19(q2,add(R,Q.shift(1),-1)),multiply19(R,add(rr,rr.dx().shift(1),-2)),-1),P);
    divisible(add(multiply19(multiply19(q2,Q),S).shift(2),multiply19(multiply19(multiply19(R,R),R),add(Q,T)),-1),P);
}

int rk(vector<Row> A,int len){
    int r=0;
    for(int j=0;j<len;j++){
        int y=r;
        while(y<int(A.size()) && A[y][j]==0)y++;
        if(y==int(A.size()))continue;
        swap(A[r],A[y]);
        int u=inv(A[r][j]);
        for(int i=r+1;i<int(A.size());i++){
            int f=u*A[i][j]%p;
            for(int k=j;k<len;k++)A[i][k]=mod(A[i][k]-f*A[r][k]);
        }
        r++;
    }
    return r;
}

void examine(const Poly &P,const Row &b){
    int d=int(b.size())-1,k=12;
    Poly A(P.h,P.d+1),power=P,check(P.h,P.d+1);
    assert(P[0][0]==0&&P[0][1]&&b[d]==1);
    for(int i=0;i<P.h;i++)for(int j=1;j<P.d;j++)A[i][j+1]=mod(j*P[i][j]);
    power=multiply19(P,P);
    power=multiply19(power,P);
    power=multiply19(power,power);
    power=multiply19(multiply19(power,power),power);
    vector<Row> z;
    for(int j=0;j<=d;j++){
        z.push_back(diagonal(A,P,k));
        check=add(check,A,b[j]);
        if(j<d)A=step(A,power);
    }
    for(auto &r:check.a)for(int x:r)assert(!x);
    // Verify b(T) divides T^2*(T^360-1)*g(T).
    Row g={2,8,8,-5,-2,-3,4,-3,4,-8,1};
    Row D(373);
    for(int j=0;j<=10;j++){
        D[362+j]=g[j];
        D[2+j]=-g[j];
    }
    for(int i=372;i>=d;i--){
        int f=mod(D[i]);
        for(int j=0;j<=d;j++)D[i-d+j]=mod(D[i-d+j]-f*b[j]);
    }
    for(int x:D)assert(x==0);
    while(z.size()<373){
        int ix=int(z.size())-d;
        Row y(k);
        for(int i=0;i<d;i++)for(int j=0;j<k;j++)y[j]-=b[i]*z[ix+i][j];
        for(int &x:y)x=mod(x);
        z.push_back(y);
    }
    for(int i=0;i<372;i++)for(int j=0;j<k;j++)z[i][j]=mod(z[i+1][j]-z[i][j]);
    cout<<"state degree "<<d<<", first differences "<<z[0][0]<<" "<<z[1][0]<<endl;
    assert(z[0][0]&&z[1][0]);
    vector<Row> B;
    for(int i=2;i<12;i++){
        Row y(k);
        for(int j=0;j<k;j++)y[j]=mod(z[i+360][j]-z[i][j]);
        B.push_back(y);
    }
    assert(rk(B,10)==10);
    for(int width=10;width<=12;width++){
        int cnt=0;
        for(int i=2;i<362;i++){
            auto C=B; C.push_back(z[i]);
            if(rk(C,width)==10)cnt++;
        }
        cout<<"width "<<width<<" phases allowing simultaneous zero "<<cnt<<"/360"<<endl;
        if(width==12)assert(!cnt);
    }
}

int main(){
    static_assert(sizeof(int)>=4);
    p=19;
    for(int t:{0,-1}){
        ifstream in("p19t"+to_string(-t)+".txt");
        int a,x,h,d,n;
        in>>a>>x>>h>>d>>n;
        assert(in&&a==19&&t==x&&h==58&&d==75&&n==(t==0?27:33));
        Row b(n+1);
        for(int &u:b){in>>u;assert(in&&u>=0&&u<p);}
        Poly P=input19(in,h,d);
        check19(in,P,t);
        string s; assert(!(in>>s));
        cout<<"p=19 t="<<t<<" equations OK"<<endl;
        examine(P,b);
    }
}
