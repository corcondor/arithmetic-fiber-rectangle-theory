// Test every column count n>=N at once. Integer interval endpoints,
// exact two-variable feasibility, no numerical tolerances.
// Build with -O3 -std=c++17 -ftrapv and leave assertions enabled.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <tuple>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions are part of the test
#endif
using L=long long;
using I=__int128;
constexpr L S=L(1)<<26;
constexpr int v[8][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1},
                       {1,1,1},{-1,-1,1},{-1,1,-1},{1,-1,-1}};
L fl(L x,L y){return x>=0?x/y:-((-x+y-1)/y);}
L ce(L x,L y){return -fl(-x,y);}
L mn(L x,L y){return min(x,y);}
L mx(L x,L y){return max(x,y);}
struct Z {
    L l,h;
    Z(L v=0):l(S*v),h(S*v){}
    Z(L a,L b):l(a),h(b){}
    Z operator-()const{return {-h,-l};}
    Z operator+(Z y)const{return {l+y.l,h+y.h};}
    Z operator-(Z y)const{return {l-y.h,h-y.l};}
    Z operator*(Z y)const{
        L a=l*y.l,b=l*y.h,c=h*y.l,d=h*y.h;
        return {fl(mn(mn(a,b),mn(c,d)),S),ce(mx(mx(a,b),mx(c,d)),S)};
    }
    Z operator*(int n)const{return n>=0?Z(l*n,h*n):Z(h*n,l*n);}
    Z operator/(int n)const{return {fl(l,n),ce(h,n)};}
    Z sq()const{
        L a=l*l,b=h*h;
        return {l<=0&&h>=0?0:fl(mn(a,b),S),ce(mx(a,b),S)};
    }
    L mag()const{return mx(-l,h);}
    Z cap(L a,L b)const{return {mx(l,a),mn(h,b)};}
};
using Triple=array<Z,3>;
struct Vec{
    Z a,b,c;
    Vec operator-(const Vec &y)const{return {a-y.a,b-y.b,c-y.c};}
    Vec operator-()const{return {-a,-b,-c};}
};
Z product(const Triple &t){return t[0]*t[1]*t[2];}
Z sum(const Triple &t){return t[0]+t[1]+t[2];}
Z sigma(const Triple &t){return t[0]*t[1]+t[1]*t[2]+t[2]*t[0];}
struct Half {L a,b,c;};
// Necessary inequalities a |alpha|+b |beta|+c <= 0.
// Eliminate |alpha|. Remaining rational lower/upper bounds on |beta|
// are compared by cross multiplication. No bounded-slope assumption.
struct Test{
    Half rows[128]; int count=0;
    L ll=0,ld=1,hl=1,hd=0;
    int s,t;
    Test(int s,int t):s(s),t(t){rows[count++]={-1,0,0};}
    bool bound(L b,L c){
        if(b==0)return c<=0;
        if(b>0){
            if(I(ll)*b>I(-c)*ld)return false;
            if(I(hl)*b>I(-c)*hd){hl=-c;hd=b;}
        }else{
            if(I(hl)*(-b)<I(c)*hd)return false;
            if(I(ll)*(-b)<I(c)*ld){ll=c;ld=-b;}
        }
        return true;
    }
    bool add(Half p){
        while(mx(mx(abs(p.a),abs(p.b)),abs(p.c))>=(L(1)<<30))p={fl(p.a,2),fl(p.b,2),fl(p.c,2)};
        assert(count<128 && abs(p.a)<(L(1)<<30) && abs(p.b)<(L(1)<<30) && abs(p.c)<(L(1)<<30));
        if(p.a<=0&&p.b<=0&&p.c<=0)return true;
        if(p.a==0)return bound(p.b,p.c);
        for(int i=0;i<count;i++){
            auto q=rows[i];
            if((q.a>0)==(p.a>0))continue;
            L b=p.a*q.b-q.a*p.b, c=p.a*q.c-q.a*p.c;
            if(!(p.a>0?bound(b,c):bound(-b,-c)))return false;
        }
        rows[count++]=p;
        return true;
    }
    bool impose(Vec x){return add({s==1?x.a.l:-x.a.h,t==1?x.b.l:-x.b.h,x.c.l});}
};
struct Shape {
    Triple x,y,D;
    Z h,eta;
    Vec f;
    Shape(Triple x,Triple y,Z h,Z e):x(x),y(y),h(h),eta(e){
        Z a;
        for(int i=0;i<3;i++){
            a=a+x[i].sq()+y[i].sq();
            D[i]=x[i].sq()-y[i].sq()-e*h;
        }
        f={a,product(x)+product(y),sigma(D)};
    }
    // F(old)-F(new) divided by eta, with F the linear combination
    // of the three normalized coordinates. The source type is used.
    Vec move(int from,int to)const{
        int u[3],w[3];
        auto dif=[&](int i,int p){return ((to/4==p)?v[to][i]:0)-((from/4==p)?v[from][i]:0);};
        int dh=2*(from/4-to/4);
        Triple r;Z a,b,c;
        for(int i=0;i<3;i++){
            u[i]=dif(i,0);w[i]=dif(i,1);
            a=a+(x[i]*u[i]+y[i]*w[i])*2+eta*(u[i]*u[i]+w[i]*w[i]);
            r[i]=(x[i]*u[i]-y[i]*w[i])*2+eta*(u[i]*u[i]-w[i]*w[i]-dh);
        }
        for(int i=0;i<3;i++){
            int j=(i+1)%3,k=(i+2)%3;
            c=c+r[i]*(D[j]+D[k])+eta*r[i]*r[j];
            b=b+x[j]*x[k]*u[i]+y[j]*y[k]*w[i]+eta*(x[i]*(u[j]*u[k])+y[i]*(w[j]*w[k]));
        }
        b=b+eta.sq()*(u[0]*u[1]*u[2]+w[0]*w[1]*w[2]);
        return {-a,-b,-c};
    }
    Vec balance(int k)const{
        int i=0;while(v[0][i]!=v[k-1][i])i++;
        int j=(i+1)%3,l=(i+2)%3;
        Z tau=(x[j]-x[l])/2;
        Z q=(x[i].sq()-y[i].sq())*2-y[j].sq()-y[l].sq()-h*eta*4-tau.sq()*2;
        return {2,x[i],q};
    }
};

struct Vertex{
    Triple x,y;Z h;
    static Vertex anchor(int j){
        int t=j%4+1;
        Triple a{};
        for(int i=0;i<t;i++)for(int r=0;r<3;r++)a[r]=a[r]+Z(v[(j/4)*4+i][r]);
        for(auto &u:a)u=u/t;
        return j<4?Vertex{a,{},1}:Vertex{{},a,-1};
    }
    static Vertex middle(const Vertex&a,const Vertex&b){
        Vertex p;
        for(int j=0;j<3;j++){p.x[j]=(a.x[j]+b.x[j])/2;p.y[j]=(a.y[j]+b.y[j])/2;}
        p.h=(a.h+b.h)/2;
        return p;
    }
    L dist(const Vertex&b)const{
        auto Q=[](Z t){return t.mag()*t.mag();};L d=Q(h-b.h)/4;
        for(int i=0;i<3;i++)d+=Q(x[i]-b.x[i])+Q(y[i]-b.y[i]);
        return d;
    }
};
using Coef=array<Z,5>;
using Idx=array<int,4>;
Z around(Z x,Z err){return {x.l-err.h,x.h+err.h};}
Coef point(Vertex p){
    Shape f(p.x,p.y,p.h,0);
    return {f.f.a,f.f.b,f.f.c,p.h*sum(f.D)*(-2),p.h.sq()*3};
}
Coef polar(const array<Vertex,8>&p,Idx r){
    Coef z{};
    // symmetric four-linear extension, on the affine hyperplane of mass 1
    Idx o={0,1,2,3};
    do{
        auto&a=p[r[o[0]]];auto&b=p[r[o[1]]];auto&c=p[r[o[2]]];auto&d=p[r[o[3]]];
        for(int i=0;i<3;i++){
            int j=(i+1)%3;
            Z x=a.x[i]*b.x[i],y=a.y[i]*b.y[i];
            z[0]=z[0]+x+y;
            z[2]=z[2]+(x-y)*(c.x[j]*d.x[j]-c.y[j]*d.y[j]);
            z[3]=z[3]-(x-y)*c.h*2;
        }
        z[1]=z[1]+a.x[0]*b.x[1]*c.x[2]+a.y[0]*b.y[1]*c.y[2];
        z[4]=z[4]+a.h*b.h*3;
    }while(next_permutation(o.begin(),o.end()));
    for(auto &x:z)x=x/24;
    return z;
}
struct Simplex{
    array<Vertex,8> V;
    vector<Coef> P;
    Shape shape(int k,Z e)const{
        auto b=V[0];
        auto widen=[](Z&z,Z v){z=Z(mn(z.l,v.l),mx(z.h,v.h));};
        for(int i=1;i<k;i++){
            for(int j=0;j<3;j++){
                widen(b.x[j],V[i].x[j]);widen(b.y[j],V[i].y[j]);
            }
            widen(b.h,V[i].h);
        }
        return Shape(b.x,b.y,b.h,e);
    }
};
struct Proof{
    int n,k,l,r,maxDepth=0;
    L visits=0, hist[6]={};
    Z eta;
    vector<Coef> marks;
    vector<Idx> ids;
    int key[4096]={};
    struct Blend{int id,other;};
    vector<Blend> blend[8][8];
    static int code(Idx a){return a[0]*512+a[1]*64+a[2]*8+a[3];}
    explicit Proof(int n,int k,int l):n(n),k(k),l(l),r(k+l),eta(0,ce(S,n)){
        assert(n>=256&&n<=100000&&k>=2&&l>=0&&k<=4&&l<=k);
        make(eta);
        index();
    }
    void make(Z eta){
        // O, T, P, Q, R, U, five H samples and one J sample.
        marks.clear();
        marks.push_back({3,1,3,-6,3});
        eta.l=0;
        Z one(1),e2=eta.sq(),e3=e2*eta;
        // A, B, W_0, -2h sum(t_i^2-u_i^2), 3h^2
        marks.push_back({e2*4,around(0,e3),around(0,(e2*64)*e2),around(0,(e2*32)*eta),e2*48});
        marks.push_back({(one+e2)*3/2,(one+e2*3)/4,e2*3,-(e2*6),e2*3});
        marks.push_back({one+e2*2,e2,e2*3,-(one+e2*2)*2,3});
        marks.push_back({one/3+e2*8/3,-one/27+e2/2,around(one/27,e2/10),-(one/3+e2*8/3)*2,3});
        marks.push_back({one/2+e2*5,e2*11/10,around(-one/16,e2),around(0,e2*3),e2*3});
        for(int j:{19,24,28,31,34,38}){
            bool h=j<38;
            Z x=Z(j)/(h?100:1000),y=(one-x)/(h?1:3);
            Vertex p={{x,x,x},h?Triple{0,0,y}:Triple{-y,y,y},x*2-1};
            auto z=point(p);
            int err[5]={h?4:8,h?2:1,h?4:2,80,30};
            for(int j=0;j<5;j++)z[j]=around(z[j],e2*err[j]);
            marks.push_back(z);
        }
    }
    void index(){
        for(int i=0;i<r;i++)for(int j=i;j<r;j++)for(int u=j;u<r;u++)for(int w=u;w<r;w++){
            Idx v={i,j,u,w};
            key[code(v)]=int(ids.size());
            ids.push_back(v);
        }
        for(int i=0;i<r;i++)for(int j=0;j<r;j++)if(i!=j){
            for(int t=1;t<=4;t++)for(int h=4;h>=t;h--)for(int q=0;q<int(ids.size());q++){
                Idx v=ids[q];
                if(count(v.begin(),v.end(),i)!=h)continue;
                *find(v.begin(),v.end(),i)=j;
                sort(v.begin(),v.end());
                blend[i][j].push_back({q,key[code(v)]});
            }
        }
    }
    Simplex cut(const Simplex&a,int i,int j)const{
        Simplex b=a;b.V[i]=Vertex::middle(b.V[i],b.V[j]);
        // For pass t, replace coefficients whose multiplicity of i >= t
        // by the average with the coefficient having one i replaced by j.
        for(auto [u,w]:blend[i][j]){
            for(int q=0;q<5;q++)b.P[u][q]=(b.P[u][q]+b.P[w][q])/2;
        }
        return b;
    }
    // If this is false the coefficient cannot lie strictly below every marker.
    bool lost(Test test,const Coef&z,Z eta)const{
        for(auto &m:marks){
            Z d=z[2]-m[2]+eta*(z[3]-m[3]+eta*(z[4]-m[4]));
            if(!test.impose({z[0]-m[0],z[1]-m[1],d}))return false;
        }
        return true;
    }

    bool visit(const Simplex &box,int level,int modes,Z eta){
        visits++;
        maxDepth=max(level,maxDepth);

        // A type in the support must have mass at least 1/n.
        for(int i:{k-1,l?l+3:-1}){
            if(i<0)continue;
            L cap=0;
            for(int j=0;j<r;j++){
                auto &p=box.V[j];
                Z c=(Z(1)+(i<4?p.h:-p.h))/2;
                for(int a=0;a<3;a++) c=c+(i<4?p.x[a]:p.y[a])*v[i][a];
                cap=mx(cap,ce(c.h,4));
            }
            if(!cap||cap<eta.l){hist[0]++;return true;}
            eta.h=mn(eta.h,cap);
        }
        make(eta);
        Shape f=box.shape(r,eta);
        auto [a,b,w]=f.f;
        // Move one copy of each of the four types to the other group.
        Z delta=sum(f.D),err=eta.sq()*12;
        if((k==4&&delta.h < -err.h)||(l==4&&delta.l > err.h)){hist[0]++;return true;}
        Z e2=Z(0,eta.h).sq(),e3=e2*eta;
        if((b.l-e3.h)*(fl(3*S,2)-4*e2.h)>=a.h*((Z(1)+e2*3)/4+e3).h){hist[0]++;return true;}
        L top=mx(f.x[0].h,f.y[2].h);
        Test z[4]={{1,1},{1,-1},{-1,1},{-1,-1}};
        auto accept=[&](Vec q){
            for(int i=0;i<4;i++)if((modes>>i&1)&&!z[i].impose(q))modes^=1<<i;
            return modes;
        };
        // Compare against T after division by A >= 6/n^2.
        Vec corner={Z(fl(S,3),S),Z(-ce(2*top+eta.h,6),ce(2*top+eta.h,6)),
                    -(a/2+eta*2+e2*32)};
        // With full support, change just one Fourier coordinate by +/-4/n.
        for(int g=0;g<2;g++){
            if((g?l:k)<4)continue;
            auto &t=g?f.y:f.x;
            for(int i=0;i<3;i++){
                int j=(i+1)%3,k2=(i+2)%3;
                Z d=(f.D[j]+f.D[k2])*(g?-1:1);
                if(!accept({-1,0,-d})){hist[1]++;return true;}
                for(int s:{1,-1}){
                    Z u=t[i]*(s*2)-eta*4;
                    if(!accept({u,t[j]*t[k2]*s,u*d})){hist[1]++;return true;}
                }
            }
        }
        if(!accept(corner)){hist[1]++;return true;}
        if(k<=3&&k+l<=4&&!accept(f.balance(k))){hist[2]++;return true;}
        for(auto &m:marks)if(!accept({a-m[0],b-m[1],w-m[2]-eta*(m[3]+eta*m[4])})){
            hist[3]++;return true;
        }
        for(int phase=0;phase<2;phase++)for(int i:{0,4,1,5,2,6,3,7}){
            if(i%4>=(i<4?k:l))continue;
            for(int j:{0,4,1,5,2,6,3,7}){
                if(i==j||((j%4>=(j<4?k:l))!=phase))continue;
                if(!accept(f.move(i,j))){hist[4]++;return true;}
            }
        }
        int ip=-1,jp=-1;
        L best=0;
        for(int i=0;i<4;i++)if(modes>>i&1){
            bool fail=false;
            for(int q=0;q<int(ids.size());q++)if(lost(z[i],box.P[q],eta)){
                fail=true;
                break;
            }
            if(!fail)modes^=1<<i;
        }
        if(!modes){hist[5]++;return true;}
        // Bisect a longest edge, or split the enclosing interval of 1/n.
        for(int i=0;i<r;i++)for(int j=0;j<i;j++){
            L g=box.V[i].dist(box.V[j]);
            if(g>best){best=g;ip=i;jp=j;}
        }
        if(level>4*r+4&&eta.h-eta.l>this->eta.h/8&&best*4<=(64*(eta.h-eta.l))*(64*(eta.h-eta.l))){L mid=(eta.l+eta.h)/2;return visit(box,level+1,modes,Z(eta.l,mid))&&visit(box,level+1,modes,Z(mid,eta.h));}
        if(best<2||level>166||visits>5000000){
            cerr<<"UNCERTIFIED n="<<n<<" k="<<k<<" l="<<l<<" sign="<<modes<<" depth="<<level<<" nodes "<<visits<<"\n";
            for(auto h:{f.x,f.y}){for(auto j:h)cerr<<double(j.l)/S<<".."<<double(j.h)/S<<" ";cerr<<"\n";}
            cerr<<"h "<<double(f.h.l)/S<<".."<<double(f.h.h)/S<<" best "<<best<<" eta "<<double(eta.l)/S<<".."<<double(eta.h)/S<<"\n";
            return false;
        }
        return visit(cut(box,ip,jp),level+1,modes,eta)&&visit(cut(box,jp,ip),level+1,modes,eta);
    }
    bool go(){
        auto start=chrono::steady_clock::now();
        Simplex box;
        for(int i=0;i<r;i++)box.V[i]=Vertex::anchor(i<k?i:4+i-k);
        for(auto t:ids)box.P.push_back(polar(box.V,t));
        bool ok=visit(box,0,15,eta);
        cout<<(ok?"PASS ":"INCOMPLETE ")<<n<<" "<<k<<" "<<l<<" "<<visits<<" "<<maxDepth;
        for(auto x:hist)cout<<" "<<x;
        cout<<" "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
        return ok;
    }
};
int main(int argc,char **argv){
    int n=argc>1?atoi(argv[1]):256;
    if((argc>2 && argc!=4) || n<256 || n>100000) return 2;
    if(argc==4 && (atoi(argv[2])<2 || atoi(argv[2])>4 ||
        atoi(argv[3])<0 || atoi(argv[3])>atoi(argv[2]) ||
        (atoi(argv[2])==2 && atoi(argv[3])==0)))return 2;
    bool ok=true;
    for(int k=2;k<=4;k++)for(int l=0;l<=k;l++)if(!(k==2&&l==0)&&(argc<4||(atoi(argv[2])==k&&atoi(argv[3])==l)))
        if(!Proof(n,k,l).go())ok=false;
    return !ok;
}
