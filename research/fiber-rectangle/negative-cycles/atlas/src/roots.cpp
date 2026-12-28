// Binary local factors for (R.11). C++17, assertions required.
// g++ -std=c++17 -O3 roots.cpp -o roots
// ./roots root_input.txt > roots.txt  (see primary.py for input)
// Each line gives an audit flag (1 for independent enumeration), dimension,
// Jordan chain lengths summing to that dimension, then the alternating Gram
// matrix as one decimal bit mask per row. For an extension of degree d, use flag 2*d+audit and insert
// d*d masks for the trace pairings before the lengths (over that field).
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using W=uint32_t;
using U=uint64_t;
constexpr int N=30;
int n;
int bit(W x){assert(x);return __builtin_ctz(x);}
int first(U x){assert(x);return __builtin_ctzll(x);}
int parity(W x){return __builtin_parity(x);}
struct Mat {
    array<W,N> a{};
    Mat &operator^=(const Mat &b){
        for(int i=0;i<n;i++)a[i]^=b.a[i];
        return *this;
    }
    Mat operator^(const Mat &b)const{Mat z=*this;return z^=b;}
    W mv(W x)const{
        W y=0;
        for(W t=x;t;t&=t-1)y^=a[bit(t)];
        return y;
    }
    Mat operator*(const Mat &b)const{
        Mat y;for(int i=0;i<n;i++)y.a[i]=mv(b.a[i]);
        return y;
    }
    bool operator==(const Mat& b)const{return a==b.a;}
    bool symmetric()const{
        for(int i=0;i<n;i++)for(int j=0;j<i;j++)
            if(((a[i]>>j)^(a[j]>>i))&1)return false;
        return true;
    }
    bool alt()const{
        for(int i=0;i<n;i++)if(a[i]>>i&1)return false;
        return symmetric();
    }
    Mat inverse()const{
        Mat x=*this,y;
        for(int i=0;i<n;i++)y.a[i]=1u<<i;
        for(int i=0;i<n;i++){
            int j=i;while(j<n&&!(x.a[j]>>i&1))j++;
            assert(j<n);
            swap(x.a[j],x.a[i]);swap(y.a[j],y.a[i]);
            for(int l=0;l<n;l++)if(l!=i&&(x.a[l]>>i&1)){
                x.a[l]^=x.a[i];y.a[l]^=y.a[i];
            }
        }
        for(int i=0;i<n;i++)assert(x.a[i]==(1u<<i));
        return y;
    }
    // q with this polar form, zero on every basis vector.
    int quad(W x)const{
        W z=0;
        while(x){
            int i=bit(x);x&=x-1;
            z^=x&a[i];
        }
        return parity(z);
    }
};
struct Row {
    U lin=0;
    static constexpr int MW=20;
    array<U,MW> p{};
    void add(const Row &v,int blocks){
        lin^=v.lin;
        for(int j=0;j<blocks;j++)p[j]^=v.p[j];
    }
};
struct Roots {
    Mat G,P,B;
    vector<Mat> dirs;
    vector<W> counts;
    U solutions=0,used=0,nodes=0;
    bool audit=false;
    int degree=1;
    vector<vector<W>> tr={{1}};
    void setup(const vector<int>& shape){
        vector<vector<int>> chains;
        int off=0,w=n/degree;
        for(int e:shape){
            for(int a=0;a<degree;a++)for(int j=0;j<e-1;j++)
                P.a[a*w+off+j]=1u<<(a*w+off+j+1);
            for(int j=0;j<min(2,e);j++){
                vector<int> b;
                for(int k=j;k<e;k+=2)b.push_back(off+k);
                chains.push_back(b);
            }
            off+=e;
        }
        B=P*P;
        assert(off==w&&G.alt()&&(G*P).symmetric()&&(G*B).alt());
        Mat inv=G.inverse();
        for(int i=0;i<(int)chains.size();i++)for(int j=0;j<=i;j++){
            const auto &s=chains[i],&t=chains[j];
            for(int k=0;k<(int)min(s.size(),t.size());k++){
                if(i==j&&!(k&1))continue;
                for(const auto& trace:tr){
                    Mat u;
                    for(int l=0;l<=k;l++)for(int x=0;x<degree;x++)
                        for(int y=0;y<degree;y++)if(trace[x]>>y&1){
                            int a=s[l]+w*x,b=t[k-l]+w*y;
                            u.a[a]|=1u<<b;
                            u.a[b]|=1u<<a;
                        }
                    assert(u.alt()&&(u*B).symmetric());
                    Mat d=inv*u;
                    assert(G*d==u&&d*B==B*d);
                    dirs.push_back(d);
                }
            }
        }
        assert(dirs.size()<=49);
        counts.assign(1u<<n,0);
    }
    // For this self-adjoint root, (R.11) is linear in the n values of q.
    void consume(const Mat &c){
        solutions++;
        Mat d=P^c;
        assert(c*c==B&&(G*d).alt());
        W basis[N]{},basisval[N]{};
        for(int i=0;i<n;i++){
            W v=d.a[i],r=G.quad(P.a[i])^G.quad(c.a[i]);
            while(v&&basis[bit(v)]){
                int k=bit(v);v^=basis[k];r^=basisval[k];
            }
            if(!v){if(r)return;}
            else{int k=bit(v);basis[k]=v;basisval[k]=r;}
        }
        // Express every admissible vector as a particular solution plus
        // an arbitrary subset of independent homogeneous solutions.
        W a=0,z[N]{};int m=0;
        for(int i=n-1;i>=0;i--){
            if(!basis[i])z[m++]=1u<<i;
            else{
                a|=W(parity(basis[i]&a)^basisval[i])<<i;
                for(int j=0;j<m;j++)z[j]|=W(parity(basis[i]&z[j]))<<i;
            }
        }
        used++;
        counts[a]++;
        for(W i=1;i<(1u<<m);i++){
            a^=z[bit(i)];
            assert(counts[a]!=UINT32_MAX);
            counts[a]++;
        }
    }
    // All affine choices are injectively parameterized by r independent
    // directions. Remove only consequences of identically satisfied equations.
    void walk(const Mat& c,const vector<Mat>& d){
        const int r=int(d.size());
        nodes++;
        if(r<=6){
            Mat u=c;
            if(u*u==B)consume(u);
            for(W k=1;k<(1u<<r);++k){
                u^=d[bit(k)];if(u*u==B)consume(u);
            }
            return;
        }
        // The independent entries of the alternating matrix G(C^2+B)
        // are polynomials in 1, x_i, x_i*x_j, i<j (x_i^2=x_i).
        const int m=r*(r-1)/2,blocks=(m+63)/64,h=n*(n-1)/2;
        assert(blocks<=Row::MW&&r<62);
        vector<Row> rows(h);
        vector<int> score(r);
        auto add=[&](const Mat& u,int type,int loc){
            bool any=false;
            Mat w=G*u;
            for(int i=0;i<n;i++){
                for(W z=w.a[i]&((1u<<i)-1);z;z&=z-1){
                    Row &s=rows[i*(i-1)/2+bit(z)];
                    if(!type)s.lin|=U(1)<<loc;
                    else s.p[loc/64]|=U(1)<<(loc%64);
                    any=true;
                }
            }
            return any;
        };
        add((c*c)^B,0,r);
        for(int i=0;i<r;i++){
            add((c*d[i])^(d[i]*c)^(d[i]*d[i]),0,i);
            for(int j=0;j<i;j++){
                if(add((d[i]*d[j])^(d[j]*d[i]),1,i*(i-1)/2+j)){
                    score[i]++;score[j]++;
                }
            }
        }
        vector<int> piv(m,-1);
        U linear[64]{};
        int rank=0;
        for(int i=0;i<h;i++){
            Row& a=rows[i];
            bool found=false;
            for(int j=0;j<blocks;j++){
                while(a.p[j]){
                    int k=64*j+first(a.p[j]);
                    if(piv[k]<0){piv[k]=i;found=true;break;}
                    a.add(rows[piv[k]],blocks);
                }
                if(found)break;
            }
            if(!found){
                U q=a.lin;
                while(q){
                    int j=first(q);
                    if(j==r)return;
                    if(!linear[j]){linear[j]=q;rank++;break;}
                    q^=linear[j];
                }
            }
        }
        if(rank>0){
            Mat a=c;
            vector<Mat> v=d;
            for(int i=0;i<r;i++)if(linear[i]){
                for(U z=linear[i]^(U(1)<<i);z;z&=z-1){
                    int j=first(z);
                    if(j==r)a^=v[i];else v[j]^=v[i];
                }
            }
            vector<Mat> f;for(int i=0;i<r;i++)if(!linear[i])f.push_back(v[i]);
            walk(a,f);return;
        }
        int j=int(max_element(score.begin(),score.end())-score.begin());
        vector<Mat> f=d;f.erase(f.begin()+j);
        walk(c,f);walk(c^d[j],f);
    }
    void independent(){
        // Bypass all pruning and, for each successful root and every q,
        // compare values on the basis. Very small dimensions only.
        assert(dirs.size()<24&&n<=14);
        vector<W> v(counts.size());U nr=0;
        for(W k=0;k<(1u<<dirs.size());k++){
            Mat u=P;for(W s=k;s;s&=s-1)u^=dirs[bit(s)];
            if(!(u*u==B))continue;
            ++nr;
            for(W q=0;q<v.size();q++){
                bool ok=true;
                for(int j=0;j<n;j++){
                    W a=P.a[j],b=u.a[j];
                    if(G.quad(a)^G.quad(b)^parity(q&(a^b))){ok=false;break;}
                }
                if(ok)++v[q];
            }
        }
        assert(nr==solutions&&v==counts);
    }
    void run(int id,const vector<int>&shape){
        setup(shape);walk(P,dirs);
        if(audit)independent();
        map<W,U> hist;
        for(auto a:counts){assert(a);hist[a]++;}
        cout<<id<<" d "<<dirs.size()<<" visited "<<nodes<<" roots "<<solutions<<" active "<<used<<" audit "<<audit<<" hist";
        for(auto [a,b]:hist)cout<<" "<<a<<":"<<b;
        cout<<endl;
    }
};
int main(int argc,char**argv){
    ifstream f;
    if(argc==2){f.open(argv[1]);assert(f);cin.rdbuf(f.rdbuf());}
    else assert(argc==1);
    int id=0,check;
    while(cin>>check>>n){
        assert(check>=0&&n>=2&&n%2==0&&n<=N);
        Roots s;s.audit=check;
        if(check>=2){
            s.degree=check/2;s.audit=check%2;
            assert(s.degree>=2&&s.degree<=4&&n%s.degree==0);
            s.tr.assign(s.degree,vector<W>(s.degree));
            for(auto& row:s.tr)for(auto& t:row){cin>>t;assert(cin&&t<(1u<<s.degree));}
        }
        vector<int> shape;
        for(int left=n/s.degree;left>0;){
            int e;cin>>e;assert(cin&&e>=1&&e<=left);
            shape.push_back(e);left-=e;
        }
        for(int j=0;j<n;j++){cin>>s.G.a[j];assert(cin&&s.G.a[j]<(1u<<n));}
        s.run(++id,shape);
    }
    assert(cin.eof()&&id>0);
    cout<<"PASS "<<id<<endl;
}
