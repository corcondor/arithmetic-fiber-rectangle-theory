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
    // It suffices to keep one copy of each orbit under the switching automorphisms.
    // Deduplicate exactly by adding one all-positive vertex and marking it by order.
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
struct Profile{
  int q[11][7]={}; I cyc[11]={};
  template<int N,int R>void compute(U id){
    Graph<N> g=plain<N>(id);
    int D[1<<N][N][R]={};
    for(int m=1;m<(1<<N);m++){
      int k=pc(m);
      for(int b=m;b;b&=b-1){
        int v=low(b),l=m^(1<<v);int *p=D[m][v];
        if(!l)p[0]=1;
        else for(int y=l;y;y&=y-1){
          int w=low(y),s=g.s(v,w),*t=D[l][w];
          p[0]+=s*t[0];
          for(int r=1;r<R;r++)p[r]+=s*t[r]+t[r-1];
        }
        for(int r=0;r<R;r++)q[k][r+1]+=p[r];
      }
    }
    // Internal cycles by direct traversal. (ordinary graph -> normalized mask)
    U nn=0;
    for(int i=1;i<N;i++)for(int j=1;j<i;j++)nn|=U(g.tri(0,i,j))<<(ix(i)+j-1);
    auto b=direct<N>(nn);I s=N*(N-1);
    for(int k=3;k<=N;k++){s*=N+1-k;cyc[k]=s/(2*k)-2*b[k-3];}
  }
};
template<int A,int B>V calc(const Profile& f,const Profile& g){
  I c[14]={};V v;
  for(int i=3;i<=A;i++)c[i]+=f.cyc[i];
  for(int i=3;i<=B;i++)c[i]+=g.cyc[i];
  for(int i=1;i<=A;i++)for(int j=1;j<=B;j++)if(i+j>2)
    for(int k=1;k<=min(i,j);k++)c[i+j]+=I(f.q[i][k])*g.q[j][k]/(2*k);
  I tot=13*12;
  for(int k=3;k<=13;k++){
    tot*=14-k;v[k-3]=(tot/(2*k)-c[k])/2;
  }
  return v;
}
template<int A,int B>void gather(vector<rec>&result){
  auto small=ordinary<A>();auto big=ordinary<B>();
  auto start=result.size();result.resize(start+small.size()*big.size());
  vector<Profile> f(small.size());
  for(int i=0;i<int(f.size());i++)f[i].compute<A,A>(small[i]);
  #pragma omp parallel for schedule(dynamic,256) num_threads(2)
  for(int j=0;j<int(big.size());j++){
    Profile h;h.compute<B,A>(big[j]);
    for(int i=0;i<int(f.size());i++){
      V v=calc<A,B>(f[i],h);
      U code=0;
      for(int x:v)code=mix(code+U(x)+1);
      result[start+j*f.size()+i]={code,(U(A)<<60)|(small[i]<<42)|big[j]};
    }
  }
  cerr<<"gathered "<<result.size()<<" at "<<sec()<<endl;
}
template<int A>pair<Graph<13>,V> verify(U x){
  U a=(x>>42)&((1<<18)-1),b=x&((U(1)<<42)-1);
  Profile f,h; f.compute<A,A>(a);h.compute<13-A,A>(b);
  return {combine<A,13-A>(a,b),calc<A,13-A>(f,h)};
}
int main(){
  vector<rec> all;all.reserve(4100000);
  gather<6,7>(all);gather<5,8>(all);gather<4,9>(all);
  sort(all.begin(),all.end());
  int best=0;map<int,int> dist;
  for(int i=0;i<(int)all.size();){
    int j=i+1;while(j<(int)all.size()&&all[i].first==all[j].first)j++;
    if(j>i+1){
      map<V,vector<pair<U,Graph<13>>>> buckets;
      for(int k=i;k<j;k++){
        auto u=all[k].second;int a=u>>60;
        auto [g,v]=a==4?verify<4>(u):(a==5?verify<5>(u):verify<6>(u));
        assert(g.b3()==v[0]);
        auto &b=buckets[v];bool dup=false;
        for(auto &p:b)if(g.iso(p.second)){dup=true;break;}
        if(!dup)b.emplace_back(u,g);
      }
      for(auto &p:buckets){
        int n=p.second.size();dist[n]++;
        if(n>best||n>=3){
          best=max(best,n);
          cout<<n<<" NCV";print_vec(p.first);cout<<" graphs";
          for(auto &q:p.second)cout<<" "<<(q.first>>60)<<","<<((q.first>>42)&((1<<18)-1))<<","<<(q.first&((U(1)<<42)-1));cout<<endl;
        }
      }
    }else dist[1]++;
    i=j;
  }
  for(auto p:dist)cout<<p.first<<":"<<p.second<<" ";cout<<endl;cerr<<"time "<<sec()<<endl;
}
