// g++ -O3 -std=c++17 totals.cpp -o totals
// ./totals > totals.txt   (Keep assertions enabled.)
#include "switch.hpp"
#ifdef NDEBUG
#error Assertions required
#endif
template<int n> int rank_of(U g){
    Graph<n> d(g);
    int r=0;
    for(int i=n-1;i>0;i--){
        int j=r;while(j<n&&!(d.a[j]>>i&1))++j;
        if(j==n)continue;
        swap(d.a[j],d.a[r]);
        for(int k=r+1;k<n;k++)if(d.a[k]>>i&1)d.a[k]^=d.a[r];
        ++r;
    }
    return r;
}
struct Row{
    U key;int signs,b;
    bool operator<(const Row &a)const{
        if(key!=a.key)return key<a.key;
        if(b!=a.b)return b<a.b;
        return signs<a.signs;
    }
};
template<int n> void run(){
    // For each normalized signing compute triangles without using the matrix formulas.
    static_assert(n==4||n==8);
    const int N=1<<ix(n);
    vector<Row> a(N);
    for(int g=0;g<N;g++){
        Graph<n> y(g);int c[n][n]{},b=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
            if(y.s(i,j)*y.s(i,k)*y.s(j,k)<0){++b;++c[i][j];++c[i][k];++c[j][k];}
        U key=0;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)
            key=4*key+(c[i][j]&3);
        a[g]={key,g,b};
    }
    sort(a.begin(),a.end());
    U count=0,B=0,V=0,unique=0,buniq=0;
    map<pair<int,int>,U> hist;map<int,U> ranks;int span=0;
    for(int i=0,j;i<N;i=j){
        for(j=i+1;j<N&&a[i].key==a[j].key;j++){}
        ++V;unique+=(j==i+1);
        for(int k=i,z;k<j;k=z){
            for(z=k+1;z<j&&a[z].b==a[k].b;z++){}
            ++B;buniq+=(z==k+1);
        }
        for(int k=i;k<j;k++)for(int l=i;l<j;l++){
            int db=a[l].b-a[k].b,r=rank_of<n>(a[k].signs^a[l].signs);
            assert(db%8==0&&r%2==0&&r<=n-2);
            assert((r==0)==(k==l));
            ++hist[{r,db}];++ranks[r];++count;
            span=gcd(span,abs(db));
        }
    }
    cout<<"summary "<<n<<" "<<N<<" "<<V<<" "<<unique<<" "<<B<<" "<<buniq<<" "<<count<<" "<<span<<"\n";
    for(auto [r,z]:ranks)cout<<"rank "<<n<<" "<<r<<" "<<z<<"\n";
    for(auto [p,z]:hist)cout<<"cell "<<n<<" "<<p.first<<" "<<p.second<<" "<<z<<"\n";
    assert(!span||span==8);
}
int main(){run<4>();run<8>();cout<<"PASS\n";}
