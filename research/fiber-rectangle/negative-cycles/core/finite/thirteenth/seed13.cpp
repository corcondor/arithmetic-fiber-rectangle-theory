// Algebraic certificate for the 13-adic layer m=-1. Requires C++17.
// Re-use the exact bivariate arithmetic and H-series verifier.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#endif
#define main states_main_unused
#include "../twelfth/states.cpp"
#undef main
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

// Return 9 rows giving up to 7p entries. Check a full polynomial recurrence.
void rows(const Poly &P,bool shifted){
    int k=7*p;
    Row b={0,1,10,6,11,8,7,10,11,1};
    Poly A(P.h+1,P.d+1),power=P,check(A.h,A.d);
    assert(P[0][0]==0&&P[0][1]);
    for(int i=0;i<P.h;i++)for(int j=0;j<P.d;j++){
        A[i+int(shifted)][j+1]=mod(j*P[i][j]);
        if(shifted) A[i+1][j]=mod(A[i+1][j]+P[i][j]);
    }
    for(int i=1;i<p-1;i++)power=power*P;
    for(int j=0;j<=9;j++){
        if(j<9){
            auto v=diagonal(A,P,k);
            for(int u:v) cout<<"0123456789ABC"[u];
            cout<<'\n';
        }
        check=add(check,A,b[j]);
        if(j<9)A=step(A,power);
    }
    for(auto &r:check.a)for(int x:r)assert(!x);
}

void seed(istream &in){
    int h=46,d=32;
    Poly P=readpoly(in,h,d+1);
    Poly q=readpoly(in,h,d),Q(p*h,d),R(p*h,d),S(p*h,d);
    for(int i=0;i<h;i++)Q[p*i]=q[i];
    for(Poly* a:{&R,&S})for(int j=0;j<p;j++){
        Poly u=readpoly(in,h,d);
        for(int i=0;i<h;i++)(*a)[p*i+j]=u[i];
    }
    string end;assert(!(in>>end));
    assert(Q[0][0] && !R[0][0] && R[1][0]==Q[0][0] && !S[0][0]);
    Poly S0=S,T=S;
    for(int i=0;i<S.h;i++)for(int j=0;j<d;j++){
        if(i%p) S0[i][j]=0;
        T[i][j]=mod(-2*(i-1)*(i-1)*S[i][j]);
    }
    divisible(add(S0,add(Q,Q.shift(0,1)).shift(p),-1),P);
    Poly rr=R*R.dx(),q2=Q*Q;
    divisible(add(q2*add(R,Q.shift(1),-1),R*add(rr,rr.dx().shift(1),-2),-1),P);
    Poly base=add(R*R*rr.dx(),rr*rr,-inv(2));
    divisible(add(add(q2*Q*S,base,-1).shift(2),R*R*R*T,-1),P);
    rows(P,true);
}

int main(int argc,char**argv){
    assert(argc==2);
    p=13;
    ifstream file("seed13.txt");
    assert(file);seed(file);
    ifstream prev(argv[1]);
    int a,b,h,d,M,n;
    prev>>a>>b>>h>>d>>M>>n;
    assert(prev&&a==p&&b==-1&&h==23&&d==33&&M==546&&n==9);
    for(int i=0;i<=n;i++){int y;prev>>y;assert(prev);}
    Poly P=readpoly(prev,h,d);
    identities(prev,P,-1);
    string end;assert(!(prev>>end));
    rows(P,false);
}
