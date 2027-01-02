#include "field.cpp"
// Inputs and outputs are polynomials over K[t]/(t^p-w). q is the outer variable.
template<int d>
struct Local {
    using F=Field<d>;
    using V=vector<F>;
    static const int cap=14;
    struct Series:array<V,cap> {Series(){for(auto& z:*this) z.resize(p);}};
    F h,c, w[cap]{};
    Series U;
    V inv1,shape;
    F pivotU;
    static V conv(const V& a,const V& b){
        V v(2*p);
        for(int i=0;i<p;++i)if(a[i])for(int j=0;j<p;++j)if(b[j])v[i+j]+=a[i]*b[j];
        return v;
    }
    F triangularU(V& v,const V& rhs) const {
        for(int i=0;i<p;++i)if(i!=6){
            F r=rhs[i]-(i>=2?2*v[i-2]:F());
            for(int j=i%2;j<i;j+=2)r+=4*(U[0][i-j]*v[j]);
            if(i==p-1)return r;
            v[i]=-r*inv1[i];
        }
        assert(false);return 0;
    }
    Series G,H; // square and its unfolded upper coefficients.
    V tripleLo=V(cap),tripleHi=V(cap);
    F triple(int l)const{
        F v=tripleLo[l];
        for(int j=1;j<=l;++j)v+=w[j]*tripleHi[l-j];
        return v;
    }
    void record(int l){
        for(int i=0;i<=l;++i)for(int j=0;j<p;++j) {
            if(j<=4)tripleLo[l]+=G[i][j]*U[l-i][4-j];
            if(j>4) tripleHi[l]+=G[i][j]*U[l-i][p+4-j];
        }
    }
    V rhs(int l)const{
        V r(p);
        for(int j=0;j<p;++j) {
            r[j]=(j-2)*(j-3)*U[l][j]+2*G[l][j];
            if(j>=2)r[j]-=2*U[l][j-2];
            else for(int i=1;i<=l;++i)r[j]-=2*w[i]*U[l-i][p+j-2];
            if(!l)continue;
            if(j)r[j]+=2*G[l-1][j-1];
            else for(int i=1;i<l;++i)r[j]+=2*w[i]*G[l-1-i][p-1];
        }
        return r;
    }
    void accumulate(int i,int l) {
        V v=conv(U[i],U[l-i]); int k=(i==l-i?1:2);
        for(int j=0;j<p;++j){
            G[l][j]+=k*v[j];
            H[l][j]+=k*v[p+j];
        }
    }
    void advance(int l){
        if(!l){
            U[0][0]=-3;
            for(int j=2;j<p-1;j+=2){
                if(j==6){U[0][j]=3*h/F(28);continue;}
                F v=U[0][j-2];
                for(int i=2;i<j;i+=2)v-=U[0][i]*U[0][j-i];
                U[0][j]=2*v*inv1[j];
            }
            shape=V(p);shape[6]=1;
            pivotU=triangularU(shape,V(p)).inverse();
        } else {
            for(int i=1;i<=l-i;++i)accumulate(i,l);
            for(int i=1;i<l;++i)if(w[i])
                for(int j=0;j<p;++j)G[l][j]+=w[i]*H[l-i][j];
            F target=G[l-1][2]+7*triple(l-1)/F(6);
            w[l]=(rhs(l)[1]-10*target)/(30*c);
            for(int j=0;j<p;++j)G[l][j]+=w[l]*H[0][j];
            V right=rhs(l);
            F t=-triangularU(U[l],right)*pivotU;
            for(int j=0;j<p;++j)U[l][j]+=t*shape[j];
            assert(U[l][1]==target);
        }
        accumulate(0,l);
        record(l);
        for(auto u:rhs(l))assert(!u);
        if(l==1)assert(w[1]*c==F(3));
        if(l%2==0)assert(!w[l]);
        for(int j=1-l%2;j<p;j+=2)assert(!U[l][j]);
    }
    F residue(int n)const {  // n=2k
        assert(n<=cap && n<p);
        V a(n),y(n),b(n+1);
        b[0]=1;
        for(int j=1;j<=n;++j)b[j]=(n+1-j)*b[j-1]/F(j);
        for(int i=1;i<n;++i) {
            a[i]=U[i][1]+n*U[i-1][0];
            for(int j=2;j<=i;++j)for(int k=1;k<=i-j;++k)
                a[i]+=b[j]*w[k]*U[i-j-k][p+1-j];
        }
        // y=q w'(q)/w(q), only degrees through n-2 enter.
        for(int i=0;i<=n-2;++i) {
            y[i]=(i+1)*w[i+1];
            for(int j=0;j<i;++j)y[i]-=y[j]*w[i+1-j];
            y[i]=y[i]/w[1];
        }
        F z;
        for(int j=1;j<n;++j)z+=a[j]*y[n-1-j];
        return z;
    }
    void measures()const {
        for(int n=2;n<=cap&&n<p;n+=2)cout<<' '<<residue(n);
        cout<<' '<<w[1]<<' '<<w[3]<<' '<<U[2][0]<<' '<<U[3][1];
        assert(residue(2)==F(-66)/F(5)&&residue(4)==trace4());
    }
    Local(F h0,F c0):h(h0),c(c0),inv1(p){
        for(int j=0;j<p;++j){
            if(j!=6&&j!=p-1)inv1[j]=F((j-6)*(j+1)).inverse();
        }
    }
    void compute(){for(int l=0;l<cap&&l<p;++l)advance(l);}
    F trace4() const{
        return U[3][1]+4*U[2][0]-192*w[3]/(5*w[1]);
    }
};
template<int d> void run(){
    using F=Field<d>;
    F h,c;
    for(int& v:F::mod)cin>>v;
    for(int& v:h.x)cin>>v;
    for(int& v:c.x)cin>>v;
    assert(cin);
    Local<d> a(h,c);
    a.compute();
    cout<<p<<' '<<d<<' '<<h;
    a.measures();
    if(h){
        Local<d> b(-h,p%4==1?-c:c);
        b.compute();
        b.measures();
        assert(a.trace4()+b.trace4()==F(246));
        assert(a.U[2][0]==-b.U[2][0]);
        assert(a.U[3][1]+b.U[3][1]==F(54));
        assert(a.w[3]/a.w[1]+b.w[3]/b.w[1]==F(-5));
    }else assert(a.trace4()==F(123));
    cout<<endl;
}
int main() {
    int d;
    while(cin>>p>>d){
        assert(p>=13&&p<=600);
        if(d==1)run<1>();
        else if(d==2)run<2>();
        else if(d==4)run<4>();
        else return 2;
    }
}
