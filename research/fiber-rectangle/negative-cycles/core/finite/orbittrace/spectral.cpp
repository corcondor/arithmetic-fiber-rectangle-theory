#include "field.cpp"
// Inputs and outputs are polynomials over K[t]/(t^p-w). q is the outer variable.
template<int d>
struct Local {
    using F=Field<d>;
    using V=vector<F>;
    static const int cap=7;
    struct Series:array<V,cap> {Series(){for(auto& z:*this) z.resize(p);}};
    F h,c, w[cap]{};
    Series U,B,C,T,phi;
    V inv1,inv2,shape,freephi;
    F ob[cap]{}, pivotU,pivotF;
    static V conv(const V& a,const V& b){
        V v(2*p);
        for(int i=0;i<p;++i)if(a[i])for(int j=0;j<p;++j)if(b[j])v[i+j]+=a[i]*b[j];
        return v;
    }
    Series product(const Series& a,const Series& b,int s)const{
        Series f;
        for(int l=0;l<=s;++l)for(int i=0;i<=l;++i){
            V v=conv(a[i],b[l-i]);
            for(int j=0;j<p;++j)f[l][j]+=v[j];
            for(int k=1;k+l<=s;++k)if(w[k])
                for(int j=0;j<p;++j)f[k+l][j]+=v[p+j]*w[k];
        }
        return f;
    }
    Series times(const Series& a,int s)const{
        Series f;
        for(int l=0;l<=s;++l){
            for(int j=1;j<p;++j)f[l][j]=a[l][j-1];
            for(int k=1;k<=l;++k)f[l][0]+=w[k]*a[l-k][p-1];
        }
        return f;
    }
    // Main equation and normalizing equation. Do not discard the resonant row at verification.
    V residual(int l, bool check)const{
        auto g=product(U,U,l);
        auto a=times(times(U,l),l);
        auto b=times(g,l);
        auto r=V(p);
        for(int j=0;j<p;++j)r[j]=(j-2)*(j-3)*U[l][j]-2*a[l][j]+2*g[l][j]+(l?2*b[l-1][j]:F());
        if(check)assert(r[6]==F());
        r[6]=U[l][1]-(l?g[l-1][2]+7*product(g,U,l-1)[l-1][4]/F(6):F());
        return r;
    }
    // Solve all but rows 6,p-1, returning the latter row. Row 6 is a free coordinate.
    F triangularU(V& v,const V& rhs) const {
        for(int i=0;i<p;++i)if(i!=6){
            F r=rhs[i]-(i>=2?2*v[i-2]:F());
            for(int j=i%2;j<i;j+=2)r+=4*(U[0][i-j]*v[j]);
            if(i==p-1)return r;
            v[i]=-r*inv1[i];
        }
        assert(false);return 0;
    }
    void pole(int l){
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
            // The coefficient of w_l in row 1 is -30c, from the omitted term -3c t^(p+1).
            auto r=residual(l,false);
            w[l]=(r[1]+10*r[6])/(30*c);
            r=residual(l,false);
            F t=-triangularU(U[l],r)*pivotU;
            for(int j=0;j<p;++j)U[l][j]+=t*shape[j];
        }
        for(auto z:residual(l,true))assert(!z);
        if(l==1)assert(w[1]*c==F(3));
        if(l%2==0)assert(!w[l]);
        for(int j=1-l%2;j<p;j+=2)assert(!U[l][j]);
    }
    // B=theta(U)/U-2, C=2t^2-B^2.
    void coeff(int l) {
        auto h0=product(U,B,l);
        const F z=F(-3).inverse();
        for(int j=0;j<p;++j){
            F v=(j-2)*U[l][j]-h0[l][j];
            for(int i=2;i<=j;i+=2)v-=U[0][i]*B[l][j-i];
            B[l][j]=v*z;
        }
        auto g=product(B,B,l);
        for(int j=0;j<p;++j)C[l][j]=F(l==0&&j==2?2:0)-g[l][j];
        T[l]=times(U,l)[l];
        assert(!T[l][0]);
    }
    V raw(int l,F r)const{
        V v(2*p);
        for(int j=0;j<p;++j)v[j]=4*T[l][j]+j*(j-1)*(j-2)*phi[l][j];
        for(int i=0;i<=l;++i)for(int j=1;j<p;++j)if(phi[l-i][j]){
            F f=phi[l-i][j], d1=j*f, d2=(j-1)*d1,g=4*r*f;
            for(int k=0;k<p;++k){
                v[j+k]+=d2*B[i][k]+d1*C[i][k];
                if(i)v[j+k]+=g*T[i-1][k];
            }
        }
        return v;
    }
    F triangularF(V& v,const V& rhs)const {
        for(int i=1;i<=p;++i)if(i!=5){
            F z=rhs[i%p];
            for(int j=1+(i+1)%2;j<i;j+=2)z+=(v[j]*j)*(C[0][i-j]+(j-1)*B[0][i-j]);
            if(i==p)return z;
            v[i]=-z*inv2[i];
        }
        assert(false);return 0;
    }
    Local(F h0,F c0):h(h0),c(c0),inv1(p),inv2(p){
        for(int j=0;j<p;++j){
            if(j!=6&&j!=p-1)inv1[j]=F((j-6)*(j+1)).inverse();
            if(j&&j!=5)inv2[j]=F(j*j)*F(j-5),inv2[j]=inv2[j].inverse();
        }
    }
    void compute(){
        F r=F(-1)/F(6);
        vector<V> high;
        for(int l=0;l<cap;++l){
            pole(l);
            coeff(l);
            if(!l){
                freephi=V(p);
                freephi[5]=1;
                pivotF=triangularF(freephi,V(p)).inverse();
            }
            auto fold=[&](V& a){
                a[0]=a[p]; // row 0 divided by w
                for(int j=0;j<l;++j)if(w[l-j])
                   for(int i=1;i<p;++i)a[i]+=w[l-j]*high[j][p+i];
            };
            V v=raw(l,r);fold(v);
            F z=-triangularF(phi[l],v)*pivotF;
            for(int j=0;j<p;++j)phi[l][j]+=z*freephi[j];
            high.push_back(raw(l,r));
            v=high.back();fold(v);
            for(int j=0;j<p;++j)if(j!=5)assert(!v[j]);
            ob[l]=v[5];
            if(l<4||l%2)assert(!ob[l]);
            if(l==4&&ob[4])break;
        }
        assert(phi[0][5]*75==F(1));
    }
    F trace4() const{
        return U[3][1]+4*U[2][0]-192*w[3]/(5*w[1]);
    }
    void show() const{
        cout<<' '<<w[1]<<' '<<w[3]<<' '<<U[2][0]<<' '<<U[3][1]<<' '
            <<trace4()<<' '<<ob[4]<<' ';
        if(!ob[4])cout<<ob[6];else cout<<'-';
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
    a.show();
    if(h){
        Local<d> b(-h,p%4==1?-c:c);
        b.compute();
        b.show();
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
