#include "field.cpp"
// Two obstructions, as polynomials in the free coefficient A[6].
// Return values on 0,...,(p-1)/6 for exact interpolation.
template<int d> void run() {
    using F=Field<d>;
    F z;
    for(int& v:F::mod)cin>>v;
    for(int& v:z.x)cin>>v;
    assert(cin && 1250*z*z-9375*z+14553==F());
    vector<F> a(p), b(p), c(p), f(p), e(p), g(p), y(p);
    F r=F(-1)/F(6),h=F(-3).inverse();
    for(int j=1;j<p-1;++j)if(j!=6)e[j]=F((j-6)*(j+1)).inverse();
    for(int j=1;j<p;++j)if(j!=5)g[j]=(F(j*j)*F(j-5)).inverse();
    cout<<p<<' '<<d<<' '<<z<<' '<<(F(9137)-2250*z)/F(2160);
    for(int x=0;x<=(p-1)/6;++x) {
        a[0]=-3;b[0]=-2;c[0]=-4;y[0]=9;f[0]=1;
        F H,C;
        for(int j=1;j<=p;++j) {
            if(j<p){
                F v;
                for(int i=1;i<j;++i)v+=a[i]*a[j-i];
                F rhs=2*(v+y[j-1]-(j>=2?z*a[j-2]:F()));
                if(j==p-1)H=rhs;
                else if(j==6){assert(!rhs);a[j]=x;}
                else a[j]=-rhs*e[j];
                if(j==p-1)a[j]=0;
                y[j]=v-6*a[j];
                F s=j*a[j];
                for(int i=1;i<j;++i)s-=a[j-i]*b[i];
                b[j]=s*h;
                F t=(j==2?2*z:F());
                for(int i=0;i<=j;++i)t-=b[i]*b[j-i];
                c[j]=t;
            }
            F u=4*r*a[j-1]*f[0];
            for(int i=1;i<j;++i)if(f[i])
                u+=f[i]*(i*((i-1)*b[j-i]+c[j-i])+4*r*a[j-1-i]);
            if(j<5)f[j]=-g[j]*u;
            else if(j==5){
                assert(u==(F(9137)-2250*z)/F(2160));
                for(int k=0;k<5;++k)f[k]=0;
                f[5]=1;
            }
            else if(j==p)C=u;
            else f[j]=-g[j]*u;
        }
        cout<<' '<<H<<' '<<C;
    }
    cout<<endl;
}
int main(){
    int d;
    while(cin>>p>>d){
        assert(p>=13&&p<=600&&p%6==1);
        if(d==1)run<1>();else if(d==2)run<2>();else return 2;
    }
}
