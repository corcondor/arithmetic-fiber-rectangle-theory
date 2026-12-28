// Classify collisions of signed K(4,n), by changing the two summands of B.
// Only n>4; the row interchange at n=4 is outside this action.
#include "class4.hpp"
#include <cstdlib>
#include <string>
#ifdef NDEBUG
#error Keep assertions enabled
#endif
struct Profile{
    Key point;
    int product,h,D;
    Pattern pairs;
    int other()const{return point[1]-product;}
    L norm()const{return L(D-3*h)*(D-3*h)-3LL*point[2];}
    bool match(const Profile &p,bool flip)const{
        if(!flip)return product==p.product&&pairs==p.pairs;
        auto copy=p.pairs;
        for(auto &z:copy)swap(z.first,z.second);
        sort(copy.begin(),copy.end());
        return product==p.other()&&pairs==copy;
    }
    bool reflection(const Profile &p)const{
        for(int flip:{0,1})if(match(p,flip)){
            int other_h=flip?-p.h:p.h;
            assert(3*(h+other_h)==2*D && h!=other_h);
            assert((h-other_h)%8==0);
            return true;
        }
        return false;
    }
};


#include <numeric>
#include <climits>

// First take a partner with the same split, then a different norm. For the
// remaining profiles, test all allowed group orders and coordinate permutations.
// Only the first satisfied condition contributes to the mutually exclusive table.
struct Direction {
    int kind=6;
    L minHeight=LLONG_MAX;
    int distance=INT_MAX;
    static Key center(const Profile &p, int orient){
        Key a{};
        for(int i=0;i<3;i++)a[i]=orient*(3*(p.pairs[i].first-p.pairs[i].second)-p.D);
        assert(a[0]+a[1]+a[2]==0);
        assert(L(a[0])*a[0]+L(a[1])*a[1]+L(a[2])*a[2]==6*p.norm());
        return a;
    }
    void add(const Profile& p, const Profile& q){
        if(p.product==q.product||p.product==q.other()){kind=0;return;}
        if(p.norm()!=q.norm()){kind=min(kind,1);return;}
        if(!(p.product&&p.other()&&q.product&&q.other())){kind=min(kind,2);return;}
        Key a=center(p,1);
        for(int z:{1,-1})if(p.D-3*p.h==z*(q.D-3*q.h)){
            assert(abs(p.D-z*q.D)<=6*order);
            if(p.D==z*q.D)kind=min(kind,3);
            Key b=center(q,z);
            sort(b.begin(),b.end());
            do{
                int diff=0,g=0;
                bool minus=true;
                for(int i=0;i<3;i++){
                    int t=a[i]-b[i];
                    g=gcd(g,t);
                    minus&=a[i]==-b[i];
                    diff=max(diff,abs(t));
                }
                distance=min(distance,diff);
                if(!g){kind=min(kind,4);continue;}
                if(minus)kind=min(kind,5);
                L h=0;
                Key u;
                for(int i=0;i<3;i++){
                    u[i]=(a[i]-b[i])/g;
                    h+=L(u[i])*u[i];
                }
                assert(h>0 && h%2==0);
                h/=2;
                L m=0;
                for(int i=0;i<3;i++)m+=L(a[i])*u[i];
                assert(h*g==m);
                for(int i=0;i<3;i++)assert(h*a[i]-m*u[i]==h*b[i]);
                minHeight=min(minHeight,h);
            }while(next_permutation(b.begin(),b.end()));
        }
    }
    int order;
    explicit Direction(int n):order(n){}
};

void directions(int n,const vector<Profile>& v){
    array<L,7> dist{};
    L low=0,near=0;
    for(int i=0,j;i<int(v.size());i=j){
        j=i+1;
        while(j<int(v.size()) && v[j].point==v[i].point)j++;
        if(i+1==j)continue;
        for(int k=i;k<j;k++){
            Direction a(n);
            for(int l=i;l<j;l++)if(l!=k)a.add(v[k],v[l]);
            dist[a.kind]++;
            if(a.kind==6){
                assert(a.minHeight!=LLONG_MAX&&a.distance!=INT_MAX);
                low+=a.minHeight<=n && a.minHeight*a.minHeight<=n;
                near+=a.distance<=3*n;
            }
        }
    }
    cout<<n<<' '<<v.size();
    for(auto a:dist)cout<<' '<<a;
    cout<<' '<<low<<' '<<near<<endl;
}

void analyze(int n,bool detailed,bool motion){
    assert(n>4&&n<=72);
    vector<Profile> v;
    // Number of compositions divided by 192, plus slack at high symmetry.
    L count=1;
    for(int i=1;i<=7;i++)count=count*(n+i)/i;
    v.reserve(count/120+8192);
    for(int Y=0;2*Y<=n;Y++){
        int X=n-Y,h=X-Y;
        auto xs=parts(X),ys=parts(Y);
        for(const auto &a:xs)for(const auto &b:ys){
            if(X==Y && a.x<b.x)continue;
            auto u=b.v;
            Pattern seen[6];int k=0;
            do{
                Pattern p=canon(a.v,u);
                if(a.x==b.x)p=min(p,canon(u,a.v));
                if(find(seen,seen+k,p)!=seen+k)continue;
                seen[k++]=p;
                int r=a.v[0]-u[0]-h,s=a.v[1]-u[1]-h,t=a.v[2]-u[2]-h;
                int W=r*s+s*t+r*t;
                Profile z={{a.a+b.a,a.b+b.b,W},a.b,h,a.a-b.a,p};
                assert(2*z.norm()==L(r-s)*(r-s)+L(s-t)*(s-t)+L(t-r)*(t-r));
                v.push_back(z);
            }while(prev_permutation(u.begin(),u.end()));
        }
    }
    sort(v.begin(),v.end(),[](const Profile &x,const Profile &y){return x.point<y.point;});
    if(motion){directions(n,v);return;}
    int all=0,big=0,coll=0,ref=0,keep=0,near=0,far=0,none=0,sameNorm=0,zero=0;
    int eq=0,neq=0,remainder=0,alt=0,gen=0,eqonly=0;
    for(int i=0,j;i<int(v.size());i=j){
        j=i+1;
        while(j<int(v.size())&&v[i].point==v[j].point)j++;
        big=max(big,j-i); all++;
        if(j==i+1)continue;
        coll+=j-i;
        for(int k=i;k<j;k++){
            const Profile &p=v[k];
            bool reflected=false,same=false,close=false,apart=false,isoNorm=false;
            bool left=false,right=false,clean=false;
            for(int l=i;l<j;l++)if(l!=k){
                const Profile &q=v[l];
                int dist=min(abs(p.product-q.product),abs(p.product-q.other()));
                reflected|=p.reflection(q);
                same|=dist==0;
                close|=L(dist)*dist<=n;
                apart|=dist>0;
                isoNorm|=p.norm()==q.norm();
                assert((p.h-q.h)%2==0);
                if(p.norm()==q.norm())assert(abs(p.D-q.D)<=6*n||abs(p.D+q.D)<=6*n);
                if(detailed&&dist){
                    if(p.norm()==q.norm())left=true;
                    else{
                        right=true;
                        clean|=p.product&&q.product&&p.other()&&q.other();
                        L a=p.D-3*p.h,b=q.D-3*q.h;
                        assert(a!=b && a!=-b && (a-b)*(a+b)==p.norm()-q.norm());
                        L gap=L(p.D)*p.D-L(q.D)*q.D-(p.norm()-q.norm());
                        assert(abs(gap)<=6LL*n*(abs(p.D)+abs(q.D))+9LL*n*n);
                    }
                }
            }
            if(detailed){
                eq+=left;neq+=right;alt+=left&&right;gen+=clean;
                eqonly+=left&&!same&&!right; remainder+=!same&&right;
            }
            assert(!reflected||same);
            ref+=reflected;keep+=same;near+=close;far+=apart;none+=!same;sameNorm+=isoNorm;
            zero+=p.product==0 || p.other()==0;
        }
    }
    if(n%4==3)assert(!ref);
    assert(coll==keep+none&&ref<=keep&&keep<=near&&near<=coll&&none<=far);
    if(detailed){
        assert(eq+neq-alt==far && eqonly+remainder==none && gen<=neq);
        cout<<n<<' '<<v.size()<<' '<<coll<<' '<<keep<<' '<<eq<<' '<<neq<<' '<<alt
            <<' '<<eqonly<<' '<<remainder<<' '<<gen<<endl;
        return;
    }
    cout<<n<<' '<<v.size()<<' '<<all<<' '<<big<<' '<<coll<<' '<<ref<<' '<<keep<<' '
        <<near<<' '<<far<<' '<<none<<' '<<sameNorm<<' '<<zero<<endl;
}
int main(int argc,char**argv){
    bool detailed=argc>1&&string(argv[1])=="--norm";
    bool motion=argc>1&&string(argv[1])=="--direction";
    if(motion) cout<<"n I same_split other_norm zero_product delta0 perm negperm residual residual_height_le_sqrtn residual_distance_le_3n"<<endl;
    else if(detailed) cout<<"n I partner keep equal_N_changed different_N_changed both only_equal_changed no_keep_with_different_N different_N_nonzero_changed"<<endl;
    else cout<<"n I V M partner reflected keep near shifted shifted_only same_N zero_product"<<endl;
    if(argc==1+detailed+motion)for(int n=5;n<=40;n++)analyze(n,detailed,motion);
    else for(int i=1+detailed+motion;i<argc;i++)analyze(atoi(argv[i]),detailed,motion);
}
