#include "paths.hpp"
using V=array<int,11>;
using rec=pair<U,U>;
inline U mix(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
template<int N> Graph<N> plain(U g){
  Graph<N> h(0);
  for(int i=0;i<N;i++)for(int j=0;j<i;j++){
    if(g&1)h.a[i]|=1<<j,h.a[j]|=1<<i;
    g>>=1;
  }
  return h;
}
template<int A,int B> Graph<13> combine(U u,U v){
  Graph<13> h(0);
  auto x=plain<A>(u);auto y=plain<B>(v);
  for(int i=0;i<A;i++)h.a[i]=x.a[i];
  for(int j=0;j<B;j++)h.a[A+j]=y.a[j]<<A;
  for(int i=0;i<13;i++)for(int j=i+1;j<13;j++)for(int k=j+1;k<13;k++)
     if(h.tri(i,j,k)){h.d[i]++;h.d[j]++;h.d[k]++;}
  return h;
}
template<int N> vector<U> ordinary(){
  vector<U> list;
  for(U p:parents(N)){
    Graph<N> g(p);
    // Try every switching of every representative and test ordinary isomorphism.
    unordered_multimap<U,U> seen;
    for(int x=0;x<(1<<N);x+=2){
      U id=0;int a[N],d[N];
      for(int i=0;i<N;i++){
        a[i]=g.a[i]^x^((x>>i&1)?(1<<N)-1:0);
        d[i]=pc(a[i]);
        id|=U(a[i]&((1<<i)-1))<<(i*(i-1)/2);
      }
      U key=0;
      for(int i=0;i<N;i++){
        int t=0;
        for(int b=a[i];b;b&=b-1)t+=d[low(b)];
        key+=mix(1+t+101*d[i]);
      }
      auto it=seen.equal_range(key);bool dup=false;
      for(auto l=it.first;l!=it.second;l++){
        auto h=plain<N>(l->second);int q[N];
        auto check=[&](auto &&rec,int i,int rem)->bool{
          if(i==N)return true;
          for(int b=rem;b;b&=b-1){
            int j=low(b);if(d[i]!=pc(h.a[j]))continue;
            int k=0;while(k<i&&((a[i]>>k)^(h.a[j]>>q[k]))%2==0)k++;
            if(k<i)continue;
            q[i]=j;if(rec(rec,i+1,rem^(1<<j)))return true;
          }
          return false;
        };
        if(check(check,0,(1<<N)-1)){dup=true;break;}
      }
      if(!dup){seen.emplace(key,id);list.push_back(id);}
    }
  }
  cerr<<"ordinary "<<N<<" "<<list.size()<<" "<<sec()<<endl;
  return list;
}

// Two-colour modules. Hashes only discard unequal candidates.
template<int n> bool same(U a,U b,int s,int t){
    if(a!=b)return false; // inputs come from distinct non-isomorphic ordinary graphs
    auto g=plain<n>(a);
    int perm[n],order[n],mask[n];
    for(int i=0;i<n;i++){
        int v=0;
        for(int j=0;j<n;j++)
            if(((s>>i)^(t>>j))%2==0&&pc(g.a[i])==pc(g.a[j])&&pc(g.a[i]&s)==pc(g.a[j]&t))v|=1<<j;
        if(!v)return false;
        mask[i]=v;order[i]=i;
    }
    sort(order,order+n,[&](int a,int b){return pc(mask[a])<pc(mask[b]);});
    auto rec=[&](auto&& self,int k,int rest)->bool{
        if(k==n)return true;
        int i=order[k];
        for(int z=rest&mask[i];z;z&=z-1){
            int j=low(z),l=0;
            while(l<k&&g.s(i,order[l])==g.s(j,perm[l]))l++;
            if(l<k)continue;
            perm[k]=j;if(self(self,k+1,rest^(1<<j)))return true;
        }
        return false;
    };
    return rec(rec,0,(1<<n)-1);
}
template<int n> U eval(U v,int h){
    auto g=plain<n>(v);
    U Y[3]={mix(0xbead),mix(0xfeed),mix(0x7abc)};
    U ways[1<<n]={},F[1<<n]={},power[n+1]={1};
    for(int i=1;i<=n;i++)power[i]=power[i-1]*mix(57);
    for(int i=0;i<n;i++){
        U D[1<<n][n]={};
        for(int m=1;m<(1<<n);m++)if(m>>i&1){
            if(pc(m)==1){D[m][i]=1;ways[m]=Y[2*(h>>i&1)];continue;}
            for(int z=m^(1<<i);z;z&=z-1){
                int a=low(z),b=m^(1<<a);U x=0;
                for(int k=b;k;k&=k-1)x+=U(g.s(a,low(k)))*D[b][low(k)];
                D[m][a]=x;
                int c=(h>>i&1)+(h>>a&1);
                if(!((h>>i&1)==1&&(h>>a&1)==0))ways[m]+=Y[c]*x;
            }
        }
    }
    F[0]=1;
    for(int m=1;m<(1<<n);m++){
        int left=m&(m-1),b=m^left;
        F[m]=F[left];
        for(int j=left;;j=(j-1)&left){
            F[m]+=ways[j|b]*F[left^j]*power[pc(j|b)];
            if(!j)break;
        }
    }
    return F[(1<<n)-1];
}
template<int n>void experiment(){
    auto reps=ordinary<n>();
    vector<rec> hashes;
    for(auto v:reps){
        U A[n][n]={};U closed=0;
        auto g=plain<n>(v);
        for(int i=0;i<n;i++){
            int D[1<<n][n]={};
            for(int m=1;m<(1<<n);m++)if(m>>i&1){
                int d=pc(m);
                if(d==1){D[m][i]=1;continue;}
                for(int z=m^(1<<i);z;z&=z-1){
                    int a=low(z),b=m^(1<<a);int x=0;
                    for(int k=b;k;k&=k-1)x+=g.s(a,low(k))*D[b][low(k)];
                    D[m][a]=x;
                    A[i][a]+=U(x)*mix(d+13);
                    if(d>=3)closed+=U(x*g.s(i,a))*mix(d+53);
                }
            }
        }
        for(int h=1;h<(1<<n);h++)if(pc(h)<=n/2){
            U sums[3]={};
            for(int i=0;i<n;i++)for(int j=0;j<i;j++)sums[(h>>i&1)+(h>>j&1)]+=A[i][j];
            U id=mix(closed+mix(sums[0])+mix(2+sums[1])+mix(4+sums[2])+mix(pc(h)+100));
            hashes.emplace_back(id,(v<<n)|h);
        }
    }
    sort(hashes.begin(),hashes.end());
    int unique=0,active=0,total=0;
    for(int i=0;i<(int)hashes.size();){
        int j=i+1;while(j<int(hashes.size())&&hashes[j].first==hashes[i].first)j++;
        vector<U> keep;
        for(int k=i;k<j;k++){
            U b=hashes[k].second;
            bool rep=false;
            for(auto a:keep)if(same<n>(a>>n,b>>n,a&((1<<n)-1),b&((1<<n)-1))){rep=true;break;}
            if(!rep)keep.push_back(b);
        }
        unique+=keep.size();
        if(keep.size()>1){
            active++;
            map<U,vector<U>> bucket;
            for(auto b:keep)bucket[eval<n>(b>>n,b&((1<<n)-1))].push_back(b);
            for(auto &p:bucket)if(p.second.size()>1){
                total++;
                if(true){
                    cout<<n<<" candidate";
                    for(auto b:p.second)cout<<" "<<(b>>n)<<","<<(b&((1<<n)-1));
                    cout<<endl;
                }
            }
        }
        i=j;
    }
    cout<<n<<" unique "<<unique<<" path ties "<<active<<" candidate groups "<<total<<endl;
}
#ifndef NCV_PORT_LIBRARY
int main(){experiment<4>();experiment<5>();experiment<6>();experiment<7>();experiment<8>();}
#endif
