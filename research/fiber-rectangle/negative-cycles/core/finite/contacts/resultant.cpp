// Recover Res_A(P,P_A) by interpolation over F_(p^3).
// C++17, no external libraries. The same field handles all specializations.
// Usage:  ./resultant 41 ../sections/surface41.txt > disc41.txt
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using std::vector;
using i64 = std::int64_t;
void require(bool ok) {
    if (!ok) throw std::runtime_error("failed a certificate condition");
}

// Nonzero elements of the cubic field are encoded by exponents of z.
// Coefficient triples (u,v,w) are numbers u+p*v+p*p*w.
struct Field {
    int p, q, M;
    vector<int> power, lg, add_one, trace;
    static constexpr int NIL = -1;
    explicit Field(int prime):p(prime),q(p*p*p),M(q-1),
                              power(M),lg(q),add_one(M),trace(M) {
        // Look for z such that z^3=a+b*z+c*z^2 and its orbit on 1
        // consists of all nonzero triples. This certifies the field.
        for (int k=1;k<q;k++) {
            int a=k%p,b=k/p%p,c=k/(p*p);
            if (!a) continue;
            std::fill(lg.begin(),lg.end(),NIL);
            int index=1,j=0;
            for (;j<M && index && lg[index]==NIL;j++) {
                power[j]=index;
                lg[index]=j;
                int u=index%p,v=index/p%p,w=index/(p*p);
                index=a*w%p + p*((u+b*w)%p)+p*p*((v+c*w)%p);
            }
            if (j==M && index==1) break;
            require(k!=q-1);
        }
        require(lg[1]==0 && lg[p-1]==M/2);
        for (int i=0;i<M;i++) {
            int k=power[i];
            require(k && lg[k]==i);
            add_one[i]=lg[k+1-(k%p==p-1?p:0)];
        }
        for (int i=0;i<M;i++) {
            int j=i*p%M, k=j*p%M;
            int t=plus(plus(i,j),k);
            trace[i]=t==NIL?0:power[t];
            require(trace[i]<p);
        }
    }
    int wrap(int k) const {return k>=M?k-M:k;}
    int plus(int a,int b) const {
        if (a==NIL) return b;
        if (b==NIL) return a;
        int t=add_one[a<b?a-b+M:a-b];
        return t==NIL?NIL:wrap(t+b);
    }
    int neg(int a) const {return a==NIL?NIL:wrap(a+M/2);}
    int mul(int a,int b) const {
        return (a==NIL||b==NIL)?NIL:wrap(a+b);
    }
    int exp(int a,int k) const {
        require(a!=NIL && k>=0);
        return int(i64(a)*k%M);
    }
    int resultant(vector<int> a) const {
        // Even a degree drop is covered: if the leading coefficient
        // specializes to zero, both homogenized forms vanish at infinity.
        if (a.back()==NIL) return NIL;
        int m=int(a.size())-1,n=m-1,z=0;
        vector<int> b(m);
        for (int i=1;i<=m;i++)
            b[i-1]=mul(a[i],lg[i%p]);
        require(b[n]!=NIL);
        while (n>0) {
            if (m&n&1) z=neg(z);
            for (int j=m;j>=n;j--) {
                if (a[j]==NIL) continue;
                int scale=neg(wrap(a[j]-b[n]+M));
                for (int i=0;i<n;i++)
                    a[j-n+i]=plus(a[j-n+i],mul(scale,b[i]));
            }
            int k=n-1;
            while (k>=0 && a[k]==NIL) --k;
            if (k<0) return NIL;
            z=mul(z,exp(b[n],m-k));
            m=n;
            n=k;
            a.swap(b);
        }
        return mul(z,exp(b[0],m));
    }
    vector<int> interpolate(const vector<vector<int>>& P) const {
        int d=int(P.size())-1;
        require(d>1 && d%p);
        // H is a concave majorant of the T-degrees. The row offsets
        // in the Sylvester determinant are -1,0,0,1,1,...,d-2,d-2
        // when an entry of the derivative is given its original index.
        // The rearrangement inequality gives the area bound below.
        vector<int> H, hull;
        for (int j=0;j<=d;j++) {
            for (auto c:P[j]) require(c>=0 && c<p);
            H.push_back(std::max(0,int(P[j].size())-1));
            while (hull.size()>1) {
                int b=hull.back(),a=hull[hull.size()-2];
                if ((H[j]-H[b])*(b-a)<(H[b]-H[a])*(j-b)) break;
                hull.pop_back();
            }
            hull.push_back(j);
        }
        int bound=-H[0];
        for (std::size_t i=1;i<hull.size();i++) {
            int a=hull[i-1],b=hull[i];
            bound+=(b-a)*(H[b]+H[a]);
        }
        require(bound<M);
        std::cerr<<"p="<<p<<" degree bound "<<bound<<" grid "<<M<<"\n";
        vector<int> inv(bound+1,0);
        vector<int> row(d+1);
        for (int j=0;j<M;j++) {
            int j1=j*p%M, j2=j1*p%M;
            if (j>j1 || j>j2) continue;
            for (int s=0;s<=d;s++) {
                int y=NIL;
                for (int i=int(P[s].size())-1;i>=0;i--)
                    y=plus(mul(y,j),lg[P[s][i]]);
                row[s]=y;
            }
            int v=resultant(row);
            if (v==NIL) continue;
            // Inverse Fourier sum over F_(p^3)^*. Process conjugate
            // triples by trace. Its normalization 1/(q-1) is -1.
            int w=v;
            if (j==j1) require(power[w]<p);
            for (int i=0;i<=bound;i++) {
                inv[i]+=j==j1?power[w]:trace[w];
                w-=j;
                if (w<0) w+=M;
            }
        }
        for (int &c:inv) c=(p-c%p)%p;
        while (!inv.empty() && !inv.back()) inv.pop_back();
        require(!inv.empty());
        return inv;
    }
};

int main(int argc,char** argv) {
    require(argc==3);
    int p=std::stoi(argv[1]);
    require(p==13 || p==17 || p==19 || p==23 || p==29 || p==31 || p==41 || p==43);
    Field F(p);
    std::ifstream in(argv[2]);
    require(in.good());
    vector<vector<int>> P;
    std::string line;
    while (std::getline(in,line)) {
        std::istringstream r(line);
        vector<int> row;
        int c;
        while (r>>c) row.push_back(c);
        if (row.empty()) continue;
        if (P.empty()) P.resize(row.size());
        require(P.size()==row.size());
        for (std::size_t s=0;s<P.size();s++) P[s].push_back(row[s]);
    }
    for (auto &v:P) while (!v.empty() && v.back()==0) v.pop_back();
    auto y=F.interpolate(P);
    for (std::size_t i=0;i<y.size();i++) std::cout<<(i?" ":"")<<y[i];
    std::cout<<"\n";
}
