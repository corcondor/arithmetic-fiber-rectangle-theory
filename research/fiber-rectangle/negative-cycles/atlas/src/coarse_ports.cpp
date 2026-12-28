// Use the existing exact ordinary representatives and two-colour path evaluation.
#define NCV_PORT_LIBRARY
#include "colored.cpp"
#include <set>
#include <functional>

template<int n>int b3of(U v,int mask){
    auto g=plain<n>(v); int ans=0;
    for(int i=0;i<n;i++)if(mask>>i&1)
        for(int j=i+1;j<n;j++)if(mask>>j&1)
            for(int l=j+1;l<n;l++)if(mask>>l&1)ans+=g.tri(i,j,l);
    return ans;
}
// An evaluation of the symmetric path polynomial.  Rank at most two.
template<int n>U plane(U id,const int *colour,U seed){
    U h[n][2],T[n][n];
    auto g=plain<n>(id);
    U z=mix(seed+7);
    for(int i=0;i<n;i++)for(int k=0;k<2;k++)h[i][k]=mix(seed+550+31*colour[i]+k);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)T[i][j]=h[i][0]*h[j][0]+h[i][1]*h[j][1];
    U P[1<<n]={},F[1<<n]={},power[n+1]={1};
    for(int i=1;i<=n;i++)power[i]=power[i-1]*z;
    for(int i=0;i<n;i++){
        U D[1<<n][n]={};
        for(int S=1;S<(1<<n);S++)if(S>>i&1){
            if(pc(S)==1){D[S][i]=1;P[S]=T[i][i];continue;}
            for(int b=S^(1<<i);b;b&=b-1){
                int j=low(b),rest=S^(1<<j);
                U w=0;
                for(int k=rest;k;k&=k-1)w+=U(g.s(j,low(k)))*D[rest][low(k)];
                D[S][j]=w;P[S]+=T[i][j]*w;
            }
        }
    }
    F[0]=1;
    for(int S=1;S<(1<<n);S++){
        int left=S&(S-1),b=S^left;
        F[S]=F[left];
        for(int j=left;;j=(j-1)&left){
            F[S]+=P[j|b]*F[left^j]*power[pc(j|b)];
            if(!j)break;
        }
    }
    return F[(1<<n)-1];
}
template<int n>void two(const vector<U>& reps){
    constexpr int all=(1<<n)-1;
    vector<rec> hashes;
    for(U v:reps){
        U A[n][n]={}; 
        auto g=plain<n>(v);
        for(int i=0;i<n;i++){
            int D[1<<n][n]={};
            for(int m=1;m<=all;m++)if(m>>i&1){
                int d=pc(m);
                if(d==1){D[m][i]=1;continue;}
                for(int z=m^(1<<i);z;z&=z-1){
                    int a=low(z),b=m^(1<<a);int x=0;
                    for(int k=b;k;k&=k-1)x+=g.s(a,low(k))*D[b][low(k)];
                    D[m][a]=x;
                    A[i][a]+=U(x)*mix(d+13);
                }
            }
        }
        for(int h=0;h<=all;h++)if(pc(h)<=n/2){
            U sums[3]={};
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)sums[(h>>i&1)+(h>>j&1)]+=A[i][j];
            U id=mix(mix(sums[0])+mix(2+sums[1])+mix(4+sums[2])+mix(pc(h)+100));
            hashes.emplace_back(id,(v<<n)|h);
        }
    }
    sort(hashes.begin(),hashes.end());
    int unique[2]={},tied[2]={},nonmono[2]={},mixed[2]={},equaltri[2]={};
    for(int i=0;i<int(hashes.size());){
        int j=i+1;while(j<int(hashes.size())&&hashes[j].first==hashes[i].first)j++;
        vector<U> keep;
        for(int k=i;k<j;k++){
            U a=hashes[k].second;bool found=false;
            for(U b:keep)if(same<n>(a>>n,b>>n,int(a&all),int(b&all))){found=true;break;}
            if(!found){keep.push_back(a);unique[(a&all)!=0]++;}
        }
        if(keep.size()>1){
            map<pair<U,U>,vector<U>> bucket;
            for(U a:keep){
                int h=int(a&all),c[n];
                for(int r=0;r<n;r++)c[r]=h>>r&1;
                bucket[{eval<n>(a>>n,h),plane<n>(a>>n,c,2719)}].push_back(a);
            }
            for(auto& row:bucket)for(U a:row.second)for(U b:row.second)if(a<b){
                int s=int(a&all),t=int(b&all),k=(s!=0);
                assert(pc(s)==pc(t));
                U x=a>>n,y=b>>n;
                tied[k]++;
                int d=b3of<n>(x,all)-b3of<n>(y,all);
                int ds=b3of<n>(x,s)-b3of<n>(y,t),dr=b3of<n>(x,s^all)-b3of<n>(y,t^all);
                if(x!=y)nonmono[k]++;
                if(ds+dr!=d)mixed[k]++;
                if(!d)equaltri[k]++;
                if(!d||ds+dr!=d)cout<<n<<" remains "<<x<<","<<s<<" "<<y<<","<<t
                    <<" tri "<<d<<" left "<<ds<<" right "<<dr<<"\n";
            }
        }
        i=j;
    }
    for(int k:{0,1})cout<<"order "<<n<<" colours "<<k+1<<" unique "<<unique[k]
        <<" ties "<<tied[k]<<" ordinary-different "<<nonmono[k]<<" mixed "<<mixed[k]
        <<" equal-b3 "<<equaltri[k]<<endl;
}

// Every coarsening with a part of size strictly less than four must
// be an isomorphic two-colouring. We throw away the 4+4 tests entirely.
template<int n>struct More{
    static constexpr int all=(1<<n)-1;
    using Map=array<unsigned char,1<<n>;
    long long input=0,nontrivial=0,examined=0,near=0,remain=0;
    U id;vector<Map> maps;
    int A[n]{},B[n]{},q=0;
    int orbit[1<<n];
    void check(){
        int a[n],b[n];
        for(int k=0;k<q;k++){
            for(int r=A[k];r;r&=r-1)a[low(r)]=k;
            for(int r=B[k];r;r&=r-1)b[low(r)]=k;
        }
        near++;
        if(plane<n>(id,a,7623)!=plane<n>(id,b,7623))return;
        if(plane<n>(id,a,25371)!=plane<n>(id,b,25371))return;
        remain++;
        cout<<n<<" fine-tie "<<id;
        for(int k=0;k<q;k++)cout<<" "<<A[k]<<","<<B[k];
        cout<<endl;
    }
    bool consistent(int r){
        // All nonempty unions of the first r parts whose size or complement is at most three.
        for(int z=1;z<(1<<r);z++){
            int a=0,b=0;
            for(int v=z;v;v&=v-1)a|=A[low(v)],b|=B[low(v)];
            int k=pc(a);
            if(min(k,n-k)<=3&&orbit[a]!=orbit[b])return false;
        }
        return true;
    }
    // While the target prefix is equivalent we use an automorphism to
    // align it pointwise as a list of cells. Only the first incompatible
    // assignment needs a full continuation.
    void choose(int r,int freebits,bool aligned){
        assert(r>=0&&r<n&&q>=3&&q<=n);
        if(r==q-1){
            if(aligned)return;
            B[r]=freebits;
            if(consistent(r))check();
            return;
        }
        unsigned char possible[1<<n]={};
        int tried[1<<n],l=0;
        for(auto &f:maps){
            int b=f[A[r]];
            if(b&~freebits)continue;
            if(!possible[b]){tried[l++]=b;possible[b]=1;}
            if(aligned){
                int j=0;while(j<r&&f[A[j]]==A[j])j++;
                if(j==r)possible[b]=2;
            }
        }
        for(int k=0;k<l;k++){
            int b=tried[k];
            if(possible[b]==2&&b!=A[r])continue;
            B[r]=b;
            bool ok=true;
            for(int j=0;j<r;j++){
                int a=A[j]|A[r],k=pc(a);
                if(min(k,n-k)<=3&&orbit[a]!=orbit[B[j]|b]){ok=false;break;}
            }
            if(ok)choose(r+1,freebits^b,possible[b]==2);
        }
    }
    void run(U v,const vector<vector<int>>& pats){
        input++;
        id=v;auto g=plain<n>(v);maps.clear();
        int p[n];
        auto next=[&](auto &self,int i,int rem)->void{
            if(i==n){
                Map f{};for(int a=1;a<=all;a++)f[a]=f[a&(a-1)]|(1<<p[low(a)]);
                maps.push_back(f);return;
            }
            for(int b=rem;b;b&=b-1){
                int j=low(b);
                if(pc(g.a[i])!=pc(g.a[j]))continue;
                int k=0;while(k<i&&g.s(i,k)==g.s(j,p[k]))k++;
                if(k==i){p[i]=j;self(self,i+1,rem^(1<<j));}
            }
        };
        next(next,0,all);
        if(maps.size()==1)return;
        nontrivial++;
        for(int i=0;i<=all;i++){
            orbit[i]=i;
            for(auto &f:maps)orbit[i]=min(orbit[i],int(f[i]));
        }
        // For full symmetry each choice is already equivalent.
        if(maps.size()==size_t(n==8?40320:n==7?5040:n==6?720:n==5?120:n==4?24:6))return;
        for(const auto &v:pats){
            q=int(v.size());
            copy(v.begin(),v.end(),A);
            examined++;
            choose(0,all,true);
        }
    }
};
template<int n>void runall(bool coarse,bool fine){
    auto reps=ordinary<n>();
    if(coarse)two<n>(reps);
    if(!fine)return;
    More<n> z;
    vector<vector<int>> pats;
    vector<int> sets;
    auto walk=[&](auto&self,int left)->void{
        if(!left){
            if(sets.size()<3)return;
            vector<int> p=sets;
            sort(p.begin(),p.end(),[](int a,int b){
                if(pc(a)!=pc(b))return pc(a)<pc(b);
                return a<b;
            });
            if(pc(p.back())<=2)return;  // Theorem 14a
            assert(pc(p[p.size()-2])<=3);
            pats.push_back(p);return;
        }
        int v=left&-left,rest=left^v;
        for(int k=rest;;k=(k-1)&rest){
            sets.push_back(v|k);self(self,left^(v|k));sets.pop_back();if(!k)break;
        }
    };
    walk(walk,(1<<n)-1);
    for(U g:reps)z.run(g,pats);
    cout<<"fine "<<n<<" graphs "<<z.input<<" symmetric "<<z.nontrivial
        <<" partitions "<<pats.size()<<" examined "<<z.examined<<" near "<<z.near
        <<" remain "<<z.remain<<endl;
}
int main(int argc,char**argv){
    bool b=argc<2||string(argv[1])!="fine";
    bool c=argc<2||string(argv[1])!="coarse";
    runall<3>(b,c);runall<4>(b,c);runall<5>(b,c);runall<6>(b,c);
    runall<7>(b,c);runall<8>(b,c);
}
