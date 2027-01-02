"""Effective bounds for the two constants in (R.12), using integer arithmetic.

From the package root:
  python -B src/primary.py --emit root_input.txt
  g++ -O3 -std=c++17 src/roots.cpp -o roots
  ./roots root_input.txt > roots.txt
  python -B src/primary.py --extend field_input.txt
  ./roots field_input.txt > roots_ext.txt
  python -B src/primary.py --rows roots.txt --extra roots_ext.txt
The default uses both tables under results/. No floating-point comparisons enter any bound.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import groupby, product
from pathlib import Path
from math import prod

ROOT = Path(__file__).resolve().parent.parent


def partitions(n, top=None):
    if not n:
        yield ()
        return
    for i in range(min(n, top or n), 0, -1):
        for s in partitions(n-i, i):
            yield (i,)+s


@lru_cache(None)
def b(q,r):
    return prod((F(q**(2*j), q**(2*j)-1) for j in range(1,r+1)),start=F(1))


def mass(q,shape):
    z = F(1)
    for s, m in Counter(shape).items():
        if s%2 and m%2:
            return F(0)
        z *= b(q, m//2)
    return z/q**sum((e+1)//2+j*e for j,e in enumerate(shape))


def dirs(shape):
    h=sorted([x for e in shape for x in (e//2,(e+1)//2) if x],reverse=True)
    return sum(j*t+t//2 for j,t in enumerate(h))


def gram_types(q,s,m):
    """One equal-size family. -1 means diagonal units, h=s alternating."""
    if s%2:
        assert m%2==0
        a=F(1)
    else:
        a=F(1,q**m) if m%2==0 else F(0)
        yield -1,1-a
    if not a:
        return
    for h in range(1 if s%2 else 2,s,2):
        yield h,a*(1-F(1,q**m))
        a/=q**m
    yield s,a


def grams(shape,q=2):
    groups=[(s,len(list(g))) for s,g in groupby(shape)]
    total=0
    for sels in product(*(list(gram_types(q,s,m)) for s,m in groups)):
        w=prod(t[1] for t in sels)
        off=0
        G=[0]*sum(shape)
        for (s,m),(h,_) in zip(groups,sels):
            for j in range(m):
                for t in range(s):
                    i=off+s*j+t
                    G[i] |= 1<<(off+s*(j if h<0 else j^1)+s-1-t)
                    if h>=0 and j==0 and t+h<s:
                        G[i] |= 1<<(off+s-1-h-t)
            off+=s*m
        total+=w
        yield w,G
    assert total==1


def tasks():
    cand=[]
    for r in range(1,12):
        for s in partitions(2*r):
            w=mass(2,s)
            if not w:continue
            if s[0]>=2*r-2 and r>6:continue
            if w < F(1,1<<21) and r>4:continue
            if dirs(s)>38:continue
            cand.append(s)
    for s in sorted(cand,key=lambda a:(dirs(a),sum(a),tuple(-k for k in a))):
        for w,G in grams(s):
            check=int(dirs(s)<=19 and len(G)<=12)
            yield s,w,G,check


def emit(name):
    a=[]
    for s,w,G,check in tasks():
        a.append(' '.join(map(str,(check,sum(s),*s,*G))))
    Path(name).write_bytes(('\n'.join(a)+'\n').encode('ascii'))
    print(len(a),'Gram matrices,',sum(int(x[0]) for x in a),'direct audits')



def trace_blocks(d):
    """Tr(b_k b_i b_j), b_i = x^i, using x^d + x + 1 (d = 2,3,4)."""
    def mul(x,y):
        z=0
        for _ in range(d):
            if x&1:z^=y
            x>>=1
            y<<=1
            if y>>d:y^=(1<<d)+3
        return z
    def tr(z):
        u=0
        for _ in range(d):
            u^=z;z=mul(z,z)
        assert 0<=u<=1
        return u
    q=2**d
    assert all(len({mul(i,j) for i in range(q)})==q for j in range(1,q))
    return [[sum(tr(mul(1<<k,mul(1<<i,1<<j)))<<j for j in range(d))
             for i in range(d)] for k in range(d)]


def ext_cases(d):
    for r in range(1,6 if d==2 else (4 if d==3 else 3)):
        for s in partitions(2*r):
            if not mass(2**d,s):continue
            if dirs(s)*d>33 or sum(s)*d>20:continue
            if d>2 and r==3 and s[0] not in (3,4,6):continue
            yield s


def ext_tasks():
    for d in range(2,5):
        b0=trace_blocks(d)
        for shape in ext_cases(d):
            for w,G in grams(shape,2**d):
                dim=len(G)
                H=[sum(row<<(dim*j) for j in range(d) if layer>>j&1)
                   for layer in b0[0] for row in G]
                audit=int(d*dirs(shape)<=18 and d*dim<=12)
                yield d,shape,w,H,audit,b0


def ext_emit(name):
    a=[]
    for d,s,w,G,check,b0 in ext_tasks():
        t=[x for u in b0 for x in u]
        a.append(' '.join(map(str,(2*d+check,len(G),*t,*s,*G))))
    Path(name).write_bytes(('\n'.join(a)+'\n').encode('ascii'))
    print(len(a),'extension Gram matrices')


def getextra(name):
    lines=Path(name).read_text(encoding='utf-8').splitlines()
    count=audits=nr=0
    stats={}
    for d,s,w,G,check,b0 in ext_tasks():
        row=lines[count].split()
        count+=1
        assert row[0:3]==[str(count),'d',str(d*dirs(s))]
        assert row[3:12:2]==['visited','roots','active','audit','hist']
        assert int(row[10])==check
        hist={int(v.split(':')[0]):int(v.split(':')[1]) for v in row[12:]}
        assert sum(hist.values())==2**len(G) and min(hist)>=1
        assert max(hist)<=int(row[8])<=int(row[6])
        a=sum(F(b,x) for x,b in hist.items())/(2**len(G))
        u=F(hist.get(1,0),2**len(G))
        h,k,y=stats.get((2**d,s),(0,0,0))
        stats[2**d,s]=h+w*a,k+w*u,y+w
        audits+=check
        nr+=int(row[6])
    assert lines[count:]==['PASS '+str(count)]
    assert all(z[2]==1 for z in stats.values())
    for (q,s),(a,u,_) in stats.items():
        if closed(q,s) is not None:
            assert closed(q,s)==(a,u),(q,s,closed(q,s),a,u)
        if sum(s)>=6 and s[0]<sum(s)-2:
            assert u==0 and a<=F(1,2)
    for q in (4,8,16):
        s0=[s for z,s in stats if z==q and sum(s)==4 and s[0]<=2]
        z=sum(mass(q,s) for s in s0)
        assert z==(b(q,2)-1)/q**2
        assert tuple(sum(mass(q,s)*stats[q,s][i] for s in s0)/z
                     for i in range(2))==squarezero(q)
    print('extended',len(stats),'partitions',count,'Gram forms',nr,'roots',audits,'independent audits')
    return {(q,s):(a,u) for (q,s),(a,u,_) in stats.items()}

def closed(q,s):
    """Conditional means (E[1/m], P(m=1)) given this Jordan shape."""
    r=sum(s)//2
    if not s:
        return F(1),F(1)
    if len(s)==1:
        p=(1-F(1,q**(2*(r//2))))/q
        return 1-p/2,1-p
    if r==1:
        return F(1),F(1)
    if r>=3 and s[0]==2*r-2:
        R=r-1
        H=2*(R//2)
        a=F(1,q)
        n2=(s[1]==2)
        # The last two values of the quadratic form on the long block.
        # Last zero and preceding one nonzero.
        v=(a*(1-a/2) if n2 else a*a)
        # Both zero.
        if R==2 and n2:
            w=a*F(1,2*q*(q-1))+(1-a)*F(1,q*q-1)
        elif R==2:
            y=(1+a)/2
            w=sum((y if i else 1-y)*(a if j==0 else 1-a)
                  /(q*q*(1+j)+2*q*(q-1)*i) for i in (0,1) for j in (0,1))
        else:
            p=1-a**(H-1)
            if n2:
                p=a*p+(1-a)*a*(1-a**(H-2))
            w=a*a*(1-p/2)
        return 1-a+a*((1-a)*v+a*w),1-a
    return None

def squarezero(q):
    """Conditional means for the pooled dimension-four P^2=0 shapes."""
    # Choose the type of quadratic form, then pool by v=sqrt([x,Px])^#.
    count=q**6+q**4-q**2
    a=u=F(0)
    for sign in (1,-1):
        rho=F(q*q+sign,2*q*q)
        z=q**3-1+sign*(q*q-q)
        both=(q**4-1-z)*q**2
        a+=rho*(both+z*q+1+z)
        u+=rho*(both+(2*z if sign==1 and q==2 else
                         1+z if sign==-1 else 0))
    assert F(count,q**4*(q**2-1)*(q**4-1))==b(q,2)/q**2-F(1,q**2)
    return a/count,u/count


def getrows(name):
    lines=Path(name).read_text(encoding='utf-8').splitlines()
    stats={}
    count=audits=nr=0
    for s,w,G,check in tasks():
        row=lines[count].split()
        count+=1
        assert row[0:3]==[str(count),'d',str(dirs(s))]
        assert row[3:12:2]==['visited','roots','active','audit','hist']
        assert int(row[9+1])==check
        hist={int(v.split(':')[0]):int(v.split(':')[1]) for v in row[12:]}
        assert sum(hist.values())==2**len(G) and min(hist)>=1
        assert max(hist)<=int(row[8])<=int(row[6])
        a=sum(F(b,x) for x,b in hist.items())/(2**len(G))
        u=F(hist.get(1,0),2**len(G))
        h,k,y=stats.get(s,(0,0,0))
        stats[s]=h+w*a,k+w*u,y+w
        audits+=check
        nr+=int(row[6])
    assert lines[count:]==['PASS '+str(count)]
    assert all(z[2]==1 for z in stats.values())
    for s,(a,u,_) in stats.items():
        if closed(2,s) is not None:
            assert closed(2,s)==(a,u),(s,closed(2,s),a,u)
        if sum(s)>=6 and s[0]<sum(s)-2:
            assert u==0 and a<=F(1,2)
    s0=[s for s in stats if sum(s)==4 and s[0]<=2]
    z=sum(mass(2,s) for s in s0)
    assert tuple(sum(mass(2,s)*stats[s][i] for s in s0)/z
                 for i in range(2))==squarezero(2)
    print('checked',len(stats),'partitions',count,'Gram forms',nr,'roots',audits,'independent audits')
    return {s:(a,u) for s,(a,u,_) in stats.items()}


def degree_counts(d):
    vals=[0]
    for i in range(1,d+1):
        pure=2**i-sum(j*vals[j] for j in range(1,i) if i%j==0)
        assert pure%i==0
        vals.append(pure//i)
    return vals


def bracket(q, stats, cutoff, extra):
    # Every unexamined choice contributes a value between 0 and 1.
    # Write the bounds using shortages so that the lower bound is
    # affected by the error only in units of missing mass.
    lo=hi=F(0)
    losses=[F(0),F(0)]
    for r in range(cutoff+1):
        hi+=b(q,r)/q**r
        def add(mass0,values):
            nonlocal lo
            lo+=mass0
            for j in range(2):losses[j]+=mass0*(1-values[j])
        if r<2:
            add(b(q,r)/q**r,(1,1))
            continue
        add(F(1,q**r),closed(q,(2*r,)))
        if r==2:
            add((b(q,2)-1)/q**2,squarezero(q))
            continue
        for shape in [(2*r-2,2),(2*r-2,1,1)]:
            add(mass(q,shape),closed(q,shape))
        if q==2:
            for s,vals in stats.items():
                if sum(s)==2*r and s[0]<2*r-2:
                    add(mass(2,s),vals)
        else:
            for (f,s),vals in extra.items():
                if q==f and sum(s)==2*r and s[0]<2*r-2:
                    add(mass(q,s),vals)
        assert lo<=hi
    # b_r(q)<2, since prod(1-q^(-2j)) >= 1-1/(q^2-1).
    missing=hi-lo
    hi+=F(2,(q-1)*q**cutoff)
    assert 0<=hi-lo and hi>0
    return [((lo-x)/hi,1-(x+(missing/2 if j==0 else missing))/hi) for j,x in enumerate(losses)]


def decimal(x,up=False,k=10):
    y=x.numerator*10**k
    j=(y+(x.denominator-1 if up else 0))//x.denominator
    return str(j//10**k)+'.'+str(j%10**k).zfill(k)


def bounds(stats,extra,stop=64):
    # Multiplicity is >=2 outside the known shapes. The first two
    # coordinates are for E[1/Z], the last two for Pr(Z=1).
    scale=10**52
    a=[[scale,scale],[scale,scale]]
    def times(x,y,j):
        return (x*y+j*(scale-1))//scale
    def mul(x,f,t,j):
        w=(scale*f.numerator+j*(f.denominator-1))//f.denominator
        while t:
            if t&1:x=times(x,w,j)
            t//=2
            if t:w=times(w,w,j)
        return x
    for d,v in enumerate(degree_counts(stop)):
        if not d:continue
        q=1<<d
        r=max(3,(145+d-1)//d)
        bnd=bracket(q,stats,r,extra)
        for i in range(2):
            for j in range(2):
                a[i][j]=mul(a[i][j],bnd[i][j],v,j)
        if d<=5 or d==stop:
            print('degree',d,'count',v,'through',r,'factor limits',
                  *(decimal(y,j==1,16) for x in bnd for j,y in enumerate(x)))
    # At degree d the chance r>=2 is at most 4*2^(-2d).
    tail=F(4,1<<stop)
    for name,(l,h) in zip(('alpha','beta'),a):
        print(name,decimal(F(l,scale)-tail,False,16),decimal(F(h,scale),True,16))
    assert a[1][1] < a[0][0]
    # Product for the mean. The omitted factors are <= exp(tail)
    # with tail <= sum_{k>K} 4k*4^(-k) <= 8(K+1)/4^(K+1).
    K=40
    L=prod((1-F(1,4**j))**(-((j+1)//2))*(1-F(2,4**j))**(-(j//2))
           for j in range(1,K+1))
    print('mean',decimal(L,False,16),decimal(L/(1-F(8*(K+1),4**(K+1))),True,16))

def check_masses(maxrho):
    for r in range(maxrho+1):
        for q in (2,4,8,16):
            assert sum(mass(q,u) for u in partitions(2*r))==b(q,r)/q**r
            assert all(sum(v for _,v in gram_types(q,s,m))==1 for s in range(1,7)
                       for m in range(1,7) if s*m%2==0)
    print('partition masses checked through r =',maxrho)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--rows',type=Path,default=ROOT/'results'/'roots.txt')
    p.add_argument('--emit',type=Path)
    p.add_argument('--extend',type=Path)
    p.add_argument('--extra',type=Path,default=ROOT/'results'/'roots_ext.txt')
    p.add_argument('--quick',action='store_true')
    opt=p.parse_args()
    if opt.extend:
        ext_emit(opt.extend)
    elif opt.emit:
        emit(opt.emit)
    else:
        data=getrows(opt.rows)
        check_masses(5 if opt.quick else 11)
        ext=getextra(opt.extra)
        bounds(data,ext)
        print('PASS')
