#pragma once
#include "tree13.hpp"
namespace Tree {
// Evaluate sum_{j=3}^{13} Gamma_j z^j modulo 2^64. A shared 11-vertex
// signed graph gets two extra vertices x and y with incidence signs r,s.
// Vertices 0..10 belong to G, x=11, y=12. Bit 11 of s signs the xy edge.
constexpr U z=0xd4160477653ab299ULL;
struct ZetaData{
    U cyc=0;
    U power[14]={};
    // Ids 0..54: unordered pairs; 55..65: singleton paths.
    int a[66],b[66],eid[11][11];
    int cnt[2048]={},allcnt[2048]={},ids[2048][66];
    ZetaData(){
        power[0]=1;
        for(int k=1;k<14;k++)power[k]=power[k-1]*z;
        int l=0;
        for(int j=1;j<11;j++)for(int i=0;i<j;i++){
            eid[i][j]=eid[j][i]=l;a[l]=i;b[l]=j;l++;
        }
        for(int j=0;j<11;j++){
            eid[j][j]=l;a[l]=b[l]=j;l++;
        }
        for(int m=1;m<2048;m++){
            for(int e=0;e<55;e++)if((m>>a[e]&1)&&(m>>b[e]&1))ids[m][cnt[m]++]=e;
            allcnt[m]=cnt[m];
            for(int e=55;e<66;e++)if(m>>b[e]&1)ids[m][allcnt[m]++]=e;
            if(pc(m)==1)cnt[m]=1;
        }
    }
};
inline const ZetaData zd;
struct Quadratic{
    U c;
    U w[66];
    // Indices 0..54 are ordinary pairs, 55..65 are y's edge to x paired with an ordinary edge.
    U raw(int s)const{
        U h=c;
        for(int e=0;e<66;e++){
            int j=e<55?zd.b[e]:11;
            h+=((s>>zd.a[e])^(s>>j))&1?-w[e]:w[e];
        }
        return h;
    }
    void split(int count,const Row* rows,U* output)const{
        if(count<42){
            for(int j=0;j<count;j++)output[j]=mix(raw(rows[j].r));
            return;
        }
        // Variables 0..5 and 6..11. Precompute the two within-part quadratic forms
        // and the six cross-part linear forms on the first part.
        U left[32],right[64],ls[32][6];
        for(int i=0;i<32;i++){
            U t=c;
            for(int e=0;e<15;e++)t+=(((i<<1)>>zd.a[e])^((i<<1)>>zd.b[e]))&1?-w[e]:w[e];
            left[i]=t;
            for(int j=6;j<12;j++){
                U v=w[j*(j-1)/2];
                for(int a=1;a<6;a++)v+=(i>>(a-1))&1?-w[j*(j-1)/2+a]:w[j*(j-1)/2+a];
                ls[i][j-6]=v;
            }
        }
        for(int i=0;i<64;i++){
            U t=0;
            for(int a=1;a<6;a++)for(int b=0;b<a;b++){
                int e=(a+6)*(a+5)/2+b+6;
                t+=((i>>a)^(i>>b))&1?-w[e]:w[e];
            }
            right[i]=t;
        }
        for(int i=0;i<count;i++){
            int a=(rows[i].r>>1)&31,b=rows[i].r>>6;
            U t=left[a]+right[b];
            for(int j=0;j<6;j++)t+=(b>>j)&1?-ls[a][j]:ls[a][j];
            output[i]=mix(t);
        }
    }
};
struct Join {
    alignas(64) U subset[2048][72],paths[2048][72];
    U disjoint[66][66],H[55][55];
    U cyc;
    void compute(const Graph<11>& g){
        auto& zt=zd;
        alignas(64) int D[1024][11];
        I C[12]={};
        // Every support and its two endpoints. Direction is fixed by endpoint order.
        for(int s=0;s<11;s++){
            paths[1<<s][55+s]=z;
            int mask=(1<<s)-1;
            for(int m=1;m<1024;m++){
                int q=(m&mask)|((m&~mask)<<1),k=pc(m)+1;
                U p=zt.power[k];
                for(int r=q;r;r&=r-1){
                    int v=low(r),h=q^(1<<v),a=0;
                    if(!h)a=g.s(s,v);
                    else{
                        int i=m^(1<<(v-(v>s)));
                        for(int t=h;t;t&=t-1){int u=low(t);a+=D[i][u]*g.s(u,v);}
                    }
                    D[m][v]=a;
                    if(v>s)paths[q|(1<<s)][zt.eid[s][v]]=p*U(a);
                    if((m&mask)==0&&k>=3)C[k]+=a*g.s(s,v);
                }
            }
        }
        cyc=0;
        for(int j=3;j<=11;j++){assert(C[j]%2==0);cyc+=U(C[j]/2)*zt.power[j];}
        // Summing over subsets of the complement enforces disjointness.
        for(int m=0;m<2048;m++){
            fill(subset[m],subset[m]+72,0);
            for(int i=0;i<zd.cnt[m];i++){
                int e=zd.ids[m][i];
                subset[m][e]=paths[m][e];
            }
        }
        for(int b=1;b<2048;b*=2)
            for(int m=b;m<2048;m=(m+1)|b)
                for(int j=0;j<72;j++)subset[m][j]+=subset[m^b][j];
        for(auto &row:disjoint)fill(row,row+66,0);
        for(int m=1;m<2047;m++){
            int q=2047-m;
            for(int i=0;i<zt.cnt[m];i++){
                int e=zt.ids[m][i];U p=paths[m][e];
                if(!p)continue;
                for(int j=0;j<zt.allcnt[q];j++){
                    int f=zt.ids[q][j];disjoint[e][f]+=p*subset[q][f];
                }
            }
        }
        for(int i=0;i<55;i++)for(int j=0;j<55;j++){
            int a=zt.a[i],b=zt.b[i],c=zt.a[j],d=zt.b[j];
            H[i][j]=z*z*(disjoint[zt.eid[a][c]][zt.eid[b][d]]+
                         disjoint[zt.eid[a][d]][zt.eid[b][c]]);
        }
    }
    Quadratic eval(int r)const{
        Quadratic f;f.c=cyc;
        auto P=subset[2047];
        U mask[55];
        for(int e=0;e<55;e++){
            mask[e]=-U(((r>>zd.a[e])^(r>>zd.b[e]))&1);
            f.c+=((P[e]*z)^mask[e])-mask[e];
            f.w[e]=P[e]*z;
        }
        for(int i=0;i<55;i++){
            U m=mask[i];
            for(int j=0;j<55;j++)f.w[j]+=(H[i][j]^m)-m;
        }
        // The two new vertices are consecutive on the cycle.
        for(int i=0;i<11;i++){
            U w=0;
            for(int j=0;j<11;j++){
                U u=P[zd.eid[i][j]];
                w+=((r>>j)&1)?-u:u;
            }
            f.w[55+i]=w*z*z;
        }
        return f;
    }
};
inline U from_vector(const array<int,11>& v){
    U t=0,tot=13*12;
    for(int k=3;k<=13;k++){tot*=14-k;t+=zd.power[k]*(tot/(2*k)-2*U(v[k-3]));}
    return t;
}
}
