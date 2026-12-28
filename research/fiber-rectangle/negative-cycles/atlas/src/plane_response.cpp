// Exhaust all assignments on four sign labels (1,s,t) with one linear relation.
// This supplementary finite test is independent of the classification in the text.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>
#ifdef NDEBUG
#error Please build without NDEBUG.
#endif
using namespace std;
namespace {
using U=uint64_t;
using P=array<U,2>;
using R=array<int,7>;
int ix(int i,int j){if(i>j)swap(i,j);assert(i!=j);return j*(j-1)/2+i;}
int edge(int i,int j){return 1<<ix(i,j);}
int orbits(int n,R col){
    R p{};
    iota(p.begin(),p.end(),0);
    int ord=0;
    long long total=0;
    do{
        bool ok=true;
        for(int i=0;i<n;++i)ok=ok&&(col[p[i]]==col[i]);
        if(!ok)continue;
        int count=0,seen=0;
        ++ord;
        for(int i=0;i<n;i++)for(int j=0;j<i;j++){
            if(seen&edge(i,j))continue;
            ++count;
            int a=i,b=j;
            do {seen|=edge(a,b);a=p[a];b=p[b];}while(!(seen&edge(a,b)));
        }
        total+=1LL<<count;
    }while(next_permutation(p.begin(),p.begin()+n));
    assert(total%ord==0);
    return int(total/ord);
}
void transform(vector<P>& v){
    int z=int(v.size());
    for(int i=1;i<z;i*=2)for(int j=0;j<z;j+=i+i)for(int k=j;k<j+i;k++)
        for(int l=0;l<2;l++){
            U x=v[k][l],y=v[k+i][l];
            v[k][l]=x+y;v[k+i][l]=x-y;
        }
}
array<U,4> inv(int a,int b,int c){
    // Common denominator over all four labels.  Each value is
    // prod_{j!=i} L_j, so the reciprocal is evaluated without a division.
    int r[4]={a+b+c,a-b+c,a+b-c,a-b-c};
    array<U,4> t{};
    for(int i=0;i<4;i++){
        t[i]=1;
        for(int j=0;j<4;j++)if(i!=j)t[i]*=U(r[j]);
    }
    return t;
}
void run(const string& a){
    R col{};
    int n=0;
    for(int i=0;i<4;i++)for(int j=0;j<a[i]-'0';j++)col[n++]=i;
    int size=1<<(n*(n-1)/2);
    vector<P> F(size),Q(size);
    array<U,4>X[]={inv(61,43,17),inv(103,14,38)};
    array<U,4>Y[]={inv(121,22,32),inv(93,72,10)};
    int count=0;
    // In Q, vertices not incident to edges may be unused or isolated.
    int X0[2][4]={{121,121-86,121-34,121-120},{155,127,79,51}};
    int Y0[2][4]={{175,131,111,67},{175,31,155,11}};
    for(int h=0;h<2;h++)for(int j=0;j<4;j++){
        assert(X0[h][j]*X[h][j]==X0[h][0]*X[h][0]);
        assert(Y0[h][j]*Y[h][j]==Y0[h][0]*Y[h][0]);
    }
    R dest{};dest.fill(-1);
    auto walk=[&](auto&& self,int i,int used,int mask,U x,U y)->void{
        if(i==n){
            ++count;
            // F is the spanning term after removing the endpoint product.
            // Q also sums over omitted vertices.  The edge variables 17,37
            // separate edge counts that may cancel at unit edge weight.
            F[mask][0]+=x;F[mask][1]+=y;
            for(int r=0;r<2;r++){
                U val=1;
                for(int a=mask;a;a&=a-1)val*=r?37:17;
                for(int j=0;j<n;j++){
                    bool start=!(used>>j&1),stop=dest[j]<0;
                    if(start&&stop)val*=1+X0[r][col[j]]*Y0[r][col[j]];
                    else if(start)val*=X0[r][col[j]];
                    else if(stop)val*=Y0[r][col[j]];
                }
                Q[mask][r]+=val;
            }
            return;
        }
        self(self,i+1,used,mask,x,y);
        for(int j=0;j<n;j++){
            if(j==i||(used>>j&1))continue;
            int k=j;while(k!=-1&&k!=i)k=dest[k];
            if(k==i)continue;
            dest[i]=j;
            self(self,i+1,used|(1<<j),mask|edge(i,j),
                 x*X[0][col[i]]*Y[0][col[j]],y*X[1][col[i]]*Y[1][col[j]]);
            dest[i]=-1;
        }
    };
    walk(walk,0,0,0,1,1);
    // A negative-edge subset g contributes the character (-1)^|mask & g|.
    transform(F);transform(Q);
    int m=orbits(n,col);
    vector<tuple<U,U,int>> values;
    vector<tuple<U,U,int>> test;
    vector<int> tri;
    for(int i=0;i<n;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)
        tri.push_back(edge(i,j)|edge(j,k)|edge(k,i));
    values.reserve(size);test.reserve(size);
    for(int g=0;g<size;g++){
        int h=0;
        for(int t:tri)h+=__builtin_parity(unsigned(g&t));
        values.emplace_back(F[g][0],F[g][1],h);
        test.emplace_back(Q[g][0],Q[g][1],h);
    }
    sort(values.begin(),values.end());
    int p=0,b=0;
    for(int i=0;i<size;i++){
        b+=!i||values[i]!=values[i-1];
        p+=!i||get<0>(values[i])!=get<0>(values[i-1])||get<1>(values[i])!=get<1>(values[i-1]);
    }
    for(int h=0;h<3;h++){
        int g=(0xabc21+h*0x148ca9)&(size-1);
        cout<<"sample "<<a<<" "<<g<<" "<<F[g][0]<<" "<<F[g][1]<<" "<<Q[g][0]<<" "<<Q[g][1]<<endl;
    }
    sort(test.begin(),test.end());
    int q=0,c=0;
    for(int i=0;i<size;i++){
        q+=!i||test[i]!=test[i-1];
        c+=!i||get<0>(test[i])!=get<0>(test[i-1])||get<1>(test[i])!=get<1>(test[i-1]);
    }
    cout<<a<<" signs "<<size<<" forests "<<count<<" orbits "<<m<<" values "<<p<<" with-b3 "<<b<<" full "<<c<<" full-with-b3 "<<q<<endl;
    assert(m>=b&&b>=p&&q==m&&c<=q);
}
}
int main(){
    for(auto a:{"1111","2111","3111","2211","4111","3211","2221"})run(a);
}
