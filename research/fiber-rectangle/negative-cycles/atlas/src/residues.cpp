// g++ -std=c++17 -O3 residues.cpp -o residues
// ./residues     Run with assertions enabled. Uses switch.hpp for representatives.
#include "switch.hpp"
#include <tuple>
#ifdef NDEBUG
#error Assertions required
#endif
template<int n> struct Local {
    Graph<n> g;
    int A[n]{},B[n]{},c[n][n]{};
    Local(U code,bool verify=false):g(code) {
        for(int i=1;i<n;++i)A[i]=g.a[i]|((pc(g.a[i])&1)<<i);
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            int t=pc(g.a[i]^g.a[j]);
            if(g.s(i,j)<0)t=n-t;
            c[i][j]=c[j][i]=t;
            if(verify){
                int v=0;for(int k=0;k<n;k++)v+=g.tri(i,j,k);
                assert(v==t);
            }
        }
        if(verify)for(int i=1;i<n;i++){
            int v=0;
            for(int j=1;j<n;j++){
                v^=((pc(A[i]&A[j])^((n/2)&(A[i]>>j)))&1)<<j;
                if(i!=j){
                    const int y=c[i][j]-c[i][0]-c[j][0];
                    assert(y%2==0&&((y/2)&1)==((v>>j)&1));
                }
            }
            B[i]=v;
            assert(!(pc(A[i])&1)&&!(pc(B[i])&1));
        }
    }
    int mv(const int *a,int x)const{
        int u=0;while(x){u^=a[low(x)];x&=x-1;}return u;
    }
    bool compatible(const Local &h)const{
        for(int i=1;i<n;i++)if(B[i]!=h.B[i]||A[i]!=g.a[i]+((c[i][0]&1)<<i)
            || ((A[i]^h.A[i])>>i&1))return false;
        for(int i=1;i<n;i++){
            int v=A[i]^h.A[i];
            if((pc(v)/2+pc(v&A[i]))&1)return false;
        }
        return true;
    }
    void test_pair(const Local &h,bool exhaustive)const{
        assert(compatible(h));
        for(int x=2;x<(1<<n);x+=2){
            if(pc(x)&1)continue;
            if(!exhaustive&&pc(x)!=2)continue;
            int y=mv(A,x), z=h.mv(h.A,x), v=y^z;
            assert(!(pc(x&v)&1));
            if(n%4==0)assert(((pc(y)^pc(z))&3)==0);
            if(n%4==2&&pc(x)==2){
                int i=low(x),j=low(x^(1<<i));
                assert(((pc(v)/2+pc(v&y))&1)==((A[i]^h.A[i])>>j&1));
            }
        }
    }
};
struct Record{
    U main=0;
    int g=0, high=0;
    bool operator<(const Record& r) const {
        return tie(main,high,g)<tie(r.main,r.high,r.g);
    }
};
void distribution(const string& name,const map<int,U>& hist,U expected){
    U a=0,b=0;for(auto [x,y]:hist){a+=y;b+=U(x)*y;}
    assert(b==expected);
    cout<<name<<" I "<<b<<" V "<<a<<" unique "<<(hist.count(1)?hist.at(1):0)
        <<" max "<<hist.rbegin()->first<<" hist";
    for(auto [x,y]:hist)cout<<' '<<x<<':'<<y;
    cout<<endl;
}
template<int n> void labelled(){
    static_assert(n%2==0&&n<=8);
    const int count=1<<ix(n), e=n*(n-1)/2;
    vector<Record> a(count);
    for(int g=0;g<count;g++){
        Local<n> u(g,true);int t=0;
        Record z;z.g=g;
        for(int i=1;i<n;i++)for(int j=0;j<i;j++){
            int k=j==0?i-1:n-1+ix(i)+j-1;
            z.main|=U(u.c[i][j]&3)<<(2*k);
            z.high|=(u.c[i][j]>>2)<<k;++t;
        }
        assert(t==e);a[g]=z;
    }
    for(int t=0;t<=n;t++){
        int keep=t==n?e:t;
        if(keep>0&&n<=4)continue;
        int mask=(1<<keep)-1;
        sort(a.begin(),a.end(),[&](Record x,Record y){
            return make_tuple(x.main,x.high&mask,x.g)<make_tuple(y.main,y.high&mask,y.g);
        });
        map<int,U> hist;
        U isoOnly=0,ambiguous=0,common=0;
        bool found=false;
        for(int i=0,j;i<count;i=j){
            j=i+1;
            while(j<count&&a[i].main==a[j].main&&!((a[i].high^a[j].high)&mask))j++;
            hist[j-i]++;
            if(j==i+1)continue;
            Local<n> u(a[i].g,true);
            bool all=true;
            for(int k=i+1;k<j;k++){
                Local<n> w(a[k].g,true);
                if(!t)u.test_pair(w,i%251==0);
                if(all&&!u.g.iso(w.g)){
                    all=false;
                    if(!found){
                        cout<<"first "<<n<<" "<<t<<" "<<a[i].g<<" "<<a[k].g<<endl;
                        found=true;
                    }
                }
            }
            if(all)isoOnly+=j-i;
            else ambiguous+=j-i;
            common+=j-i;
        }
        assert(common==ambiguous+isoOnly);
        distribution("label "+to_string(n)+" "+to_string(t)+" isoOnly "+to_string(isoOnly)
             +" noniso "+to_string(ambiguous),hist,count);
    }
}
// Colour refinement is only used as a filter. A match needs a permutation.
template<int n> struct Colour {
    int c[n][n]{};
    U h[n]{};
    U key(U code,int mask){
        Local<n> g(code);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
            c[i][j]=g.c[i][j]&mask;
            h[i]+=U(1)<<(4*c[i][j]);
        }
        U sum=0,v[n]={};
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++)if(i!=j){
                U t=h[j]*UINT64_C(0xd137073808009b69)+c[i][j];
                t=(t^(t>>23))*UINT64_C(0xff51afd7ed558ccd);
                v[i]+=t^(t>>19);
            }
            sum+=(v[i]^(v[i]>>31))*UINT64_C(0xc4ceb9fe1a85ec53);
        }
        for(int i=0;i<n;i++)h[i]=v[i];
        return sum;
    }
    bool iso(const Colour& b)const{
        int cand[n]{},ord[n],to[n];
        for(int i=0;i<n;i++){
            ord[i]=i;
            for(int j=0;j<n;j++)if(h[i]==b.h[j])cand[i]|=1<<j;
            if(!cand[i])return false;
        }
        sort(ord,ord+n,[&](int i,int j){return pc(cand[i])<pc(cand[j]);});
        auto rec=[&](auto &&go,int k,int unused)->bool{
            if(k==n)return true;
            int i=ord[k];
            for(int r=unused&cand[i];r;r&=r-1){
                int j=low(r),t=0;
                for(;t<k;t++)if(c[i][ord[t]]!=b.c[j][to[t]])break;
                if(t<k)continue;
                to[k]=j;if(go(go,k+1,unused^(1<<j)))return true;
            }
            return false;
        };
        return rec(rec,0,(1<<n)-1);
    }
};
template<int n>void unlabelled(const vector<U>& reps){
    for(int mask:{3,7,15}){
        if(mask>3&&n-2<=mask/2)continue;
        vector<pair<U,U>> v;
        for(auto x:reps)v.emplace_back(Colour<n>().key(x,mask),x);
        sort(v.begin(),v.end());
        map<int,U> hist;
        bool found=false;
        for(size_t i=0,j;i<v.size();i=j){
            for(j=i+1;j<v.size()&&v[j].first==v[i].first;j++){}
            if(j==i+1){++hist[1];continue;}
            vector<pair<Colour<n>,vector<U>>> p;
            for(size_t t=i;t<j;t++){
                Colour<n> a;a.key(v[t].second,mask);
                size_t k=0;while(k<p.size()&&!a.iso(p[k].first))k++;
                if(k==p.size())p.push_back({a,{}});
                auto &z=p[k].second;
                if(!z.empty()){
                    assert(!Graph<n>(z[0]).iso(Graph<n>(v[t].second)));
                    if(!found){cout<<"unlabel-example "<<n<<" "<<mask+1<<" "<<z[0]<<" "<<v[t].second<<endl;found=true;}
                }
                z.push_back(v[t].second);
            }
            for(auto& w:p)++hist[w.second.size()];
        }
        distribution("unlabel "+to_string(n)+" mod "+to_string(mask+1),hist,reps.size());
    }
}
int main(){
    labelled<4>();labelled<6>();labelled<8>();
    auto v=parents(7);
    v=grow<8>(v,243);unlabelled<8>(v);
    v=grow<9>(v,2038);v=grow<10>(v,33120);unlabelled<10>(v);
    cout<<"PASS"<<endl;
}
