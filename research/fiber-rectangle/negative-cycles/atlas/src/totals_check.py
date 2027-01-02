"""Check the finite labelled mean against all signings at n=4,8.
Compute rigorous intervals for the two constants controlling the effect of adding b3.
Independent exact rational generating functions, standard library only.
"""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import comb, gcd
from collections import Counter
import argparse

ROOT=Path(__file__).resolve().parents[1]

@lru_cache(None)
def b(q,r):
    if r==0:return F(1)
    return b(q,r-1)*F(q**(2*r),q**(2*r)-1)

def counts(d):
    a=[0]*(d+1)
    for i in range(1,d+1):
        v=2**i-sum(j*a[j] for j in range(1,i) if i%j==0)
        assert v%i==0
        a[i]=v//i
    return a

def finite(n):
    # m/2, half rank, exponent of posterior Gauss bias.
    assert n%4==0
    h=(n-2)//2
    sign=(-1)**(n//4)
    c=Counter({(0,0,0):F(1)})
    def multiply(c,dim,rank,eps,q,num):
        assert num>=0
        if not num:return c
        cap=h//dim
        a=[F(1)]+[b(q,r)/4**(rank*r) for r in range(1,cap+1)]
        # coefficients of a(z)^num by logarithmic differentiation
        v=[F(1)]
        for k in range(1,cap+1):
            v.append(sum(((num+1)*i-k)*a[i]*v[k-i] for i in range(1,k+1))/k)
        out=Counter()
        for (p,r,s),w in c.items():
            for k in range((h-p)//dim+1):
                out[p+dim*k,r+rank*k,s+eps*k]+=w*v[k]
        return out
    for s in range(1,h+1):
        c=multiply(c,s,s-1,1+(s%2==0),2,1)
    for d,k in enumerate(counts(h//2)):
        if not d:continue
        for s in range(2,h//d+1,2):
            c=multiply(c,d*s,d*s,0,1<<d,k-(d==1))
    out=Counter()
    for (p,r,s),w in c.items():
        if p==h:
            out[2*r]+=w*(1+F(sign,1<<s))/(1+F(sign,1<<h))/b(2,h)
    assert out[0]==1
    return out

def read_totals():
    text=(ROOT/'results'/'totals.txt').read_text(encoding='utf8')
    assert text.strip().endswith('PASS')
    for n in (4,8):
        rows=[r.split() for r in text.splitlines() if r.startswith(('summary '+str(n)+' ','rank '+str(n)+' ','cell '+str(n)+' '))]
        N,V,unique,B,buniq,ordered,step=map(int,rows[0][2:])
        assert V<=B<=N and unique<=buniq<=B and N==2**comb(n-1,2)
        a={int(r[2]):int(r[3]) for r in rows if r[0]=='rank'}
        cells={(int(r[2]),int(r[3])):int(r[4]) for r in rows if r[0]=='cell'}
        assert all(y%8==0 and cells[r,-y]==v for (r,y),v in cells.items())
        assert sum(cells.values())==sum(a.values())==ordered
        assert gcd(*(y for r,y in cells))==step
        x=finite(n)
        assert {r:int(N*p) for r,p in x.items() if p}==a
        assert all((N*p).denominator==1 for p in x.values())
        print("rank counts checked",n,sorted(a.items()),"span",step)


def sqrt_bound(x,up=False):
    from math import isqrt
    S=10**34
    return F(isqrt(x.numerator*S*S//x.denominator)+int(up),S)

def atan1(q,r):
    # 2r terms, starting positive, ending negative.
    v=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(2*r))
    return v,v+F(1,(4*r+1)*q**(4*r+1))

def interval(x,y):
    S=10**16
    lo=x.numerator*S//x.denominator
    hi=-((-y.numerator*S)//y.denominator)
    return f'{lo//S}.{lo%S:016d}',f'{hi//S}.{hi%S:016d}'

def exact_constant(K=30):
    # G(x) marks half rank. Logarithmic differentiation includes all irreducibles.
    c=[F(1)]
    for k in range(1,K+1):
        c.append(sum(c[k-i]*sum(
            F(j*2**((i//j) if not j%2 else 0),4**i)/(1-F(1,4**(i//j)))
            for j in range(1,i+1) if i%j==0) for i in range(1,k+1))/k)
    assert c[1]==F(1,3) and all(y>0 for y in c)
    # m - partial sum of c bounds uncomputed positive coefficients.
    H=48
    m0=F(1)
    for k in range(1,H+1):
        m0/=(1-F(1,4**k))**((k+1)//2)*(1-F(2,4**k))**(k//2)
    m1=m0/(1-F(8*(H+1),4**(H+1)))
    assert sum(c)<=m1
    a,b=atan1(5,15)
    u,v=atan1(239,5)
    p0=16*a-4*v
    p1=16*b-4*u
    def coeff(i,up=False):
        return sqrt_bound(F(384)/(p0 if up else p1)/(1-F(1,4**i)),up)
    low=sum(c[i]*coeff(i) for i in range(1,K+1))+(m0-sum(c))*sqrt_bound(F(384)/p1)
    high=sum(c[i]*coeff(i,True) for i in range(1,K+1))+(m1-sum(c))*coeff(K+1,True)
    assert low<=high and high-low<F(1,10**16)
    for i in range(1,5):
        print('limit rank mass',2*i,c[i])
    print('mean',*interval(m0,m1))
    print('exact b3 constant',*interval(low,high))
    print('exact b3 deficit',*interval(low/2,high/2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--quick",action="store_true")
    opt=p.parse_args()
    read_totals()
    for n in (4,8,12,16,20,24,28,32):
        v=finite(n)
        N=2**comb(n-1,2)
        assert all((w*N).denominator==1 for w in v.values())
        print('finite labelled mean',n,f'{float(sum(v.values())):.12f}')
    exact_constant()
    print("PASS")
