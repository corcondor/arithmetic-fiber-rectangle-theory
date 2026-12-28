"""Integer identity tests for short labels and a parity table. No external modules."""
import argparse
from itertools import combinations as pairs_of, permutations, product
from random import Random
from collections import Counter
from math import prod

def pairs(n):
    for i in range(n):
        for j in range(i):
            yield i,j

def random_sign(n,r):
    a=[[0]*n for i in range(n)]
    for i,j in pairs(n):a[i][j]=a[j][i]=r.choice([-1,1])
    return a

def normalized(s,r=0):
    q=list(s[r]);q[r]=1
    return [[a*q[i]*q[j] for j,a in enumerate(row)] for i,row in enumerate(s)]

def direct(s):
    n=len(s);h=[[0,0] for i in range(n)]
    for k in [3,4]:
        for a in pairs_of(range(n),k):
            for w in permutations(a[1:]):
                if w[0]>w[-1]:continue
                y=(a[0],)+w
                if prod(s[y[i-1]][y[i]] for i in range(k))<0:
                    for i in a:h[i][k-3]+=1
    return h

def tr(a):return list(map(list,zip(*a)))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mul(*ms):
    m=ms[0]
    for v in ms[1:]:
        t=tr(v);m=[[dot(x,y) for y in t] for x in m]
    return m
def add(m,n,c=1,d=1):
    return [[c*x+d*y for x,y in zip(a,b)] for a,b in zip(m,n)]
def block(y,c,b):return [x+z for x,z in zip(y,c)]+[x+z for x,z in zip(tr(c),b)]

def marks(s):
    n=len(s)
    t=mul(s,s)
    return [[((n-1)*(n-2)-dot(s[i],t[i]))//4,
             ((n-1)*(n-2)*(n-3)+(2*n-3)*(n-1)-dot(t[i],t[i]))//4]
            for i in range(n)]

def pair_test(s,h,i,j):
    y=normalized(s,i)
    a,b=([x for x in range(len(y)) if x!=i and y[j][x]==t] for t in (1,-1))
    u={x:sum(y[x][v] for v in b) for x in a}
    v={x:sum(y[x][z] for z in a) for x in b}
    z=sum(u.values())
    w=[(y[x][t],r[x]+r[t]) for r in (u,v) for x,t in pairs_of(r,2)]
    assert h[i][0]-h[j][0]==-z
    assert h[i][1]-h[j][1]==-sum(y0*b0 for y0,b0 in w)
    assert sum(r*r for _,r in w)==(len(a)-2)*dot(u.values(),u.values())+(len(b)-2)*dot(v.values(),v.values())+2*z*z
    if not z:assert (h[i][1]-h[j][1])%4==0

def mark_table(s,p=None,q=None,verify=True):
    h=marks(s);n=len(s)
    tags=[(d%p,v%q) if p else (d,v) for d,v in h]
    z=[]
    for omit in range(-1,0) if n%2 else range(n):
        T=[k for k in range(n) if k!=omit]
        sw=[prod(row[k] for k in T if i!=k) for i,row in enumerate(s)]
        table=[]
        for i,j in pairs(n):
            a=sum(s[i][j]*s[i][k]*s[j][k]<0 for k in T)%2
            if verify:assert (-1)**a==s[i][j]*sw[i]*sw[j]
            table.append((*sorted((tags[i],tags[j])),a))
        z.append(tuple(sorted(table)))
    return tuple(sorted(tags)),min(z)

def block_test(r,n,m):
    y=random_sign(n,r);b=random_sign(2*m,r);b1=random_sign(2*m,r)
    u=[r.choice([1,-1]) for i in range(m)]
    c=[[r.choice([1,-1]) for j in range(2*m)] for i in range(n)]
    c1=[row[:] for row in c]
    for row in c1:
        for j,t in enumerate(u):
            if r.randrange(2):row[2*j],row[2*j+1]=t*row[2*j+1],t*row[2*j]
    R,R1=([[ (row[2*j]-u[j]*row[2*j+1])//2 for j in range(m)] for row in z] for z in (c,c1))
    s,s1=block(y,c,b),block(y,c1,b1)
    mm,nn=mul(c,tr(c)),mul(c1,tr(c1))
    D=add(mm,nn,1,-1)
    assert D==add(mul(R,tr(R)),mul(R1,tr(R1)),2,-2)
    F=add(mul(c,b,tr(c)),mul(c1,b1,tr(c1)),1,-1)
    H=add(add(mul(mm,mm),mul(nn,nn),1,-1),add(mul(c,b,b,tr(c)),mul(c1,b1,b1,tr(c1)),1,-1))
    g=add(mul(s,s,s),mul(s1,s1,s1),1,-1)
    f=add(mul(s,s,s,s),mul(s1,s1,s1,s1),1,-1)
    dy=mul(D,y);dyy=mul(dy,y);ydy=mul(y,D,y);yf=mul(y,F)
    Z=r.sample(range(n),r.randint(1,n-1))
    E=[[v for v in mul(y,rr)[k]] for rr in (R,R1) for k in Z]
    for i in range(n):
        assert g[i][i]==2*dy[i][i]+F[i][i]
        assert f[i][i]==2*dyy[i][i]+ydy[i][i]+2*yf[i][i]+H[i][i]
        aa=sum(dy[i][j]*y[j][i] for j in range(n) if j not in Z)
        extra=sum((dot(E[j],R[i])-dot(E[j+len(Z)],R1[i]))*y[i][k] for j,k in enumerate(Z))
        assert 2*dyy[i][i]==2*aa+4*extra

def class_reps(n):
    # Complete small census by normalizing at every point and permuting the others.
    unseen=set(range(1<<(n-1)*(n-2)//2))
    ix=list(pairs(n-1))
    while unseen:
        mask=min(unseen)
        s=[[1-int(i==j) for j in range(n)] for i in range(n)]
        for t,(i,j) in enumerate(ix):
            if mask>>t&1:s[i+1][j+1]=s[j+1][i+1]=-1
        for r in range(n):
            a=normalized(s,r)
            for w in permutations([i for i in range(n) if i!=r]):
                unseen.discard(sum((a[w[i]][w[j]]<0)<<t for t,(i,j) in enumerate(ix)))
        yield s

def go(quick):
    r=Random(782430)
    for i in range(6 if quick else 80):
        n=r.randrange(5,14);s=random_sign(n,r)
        h=marks(s);assert h==direct(s)
        for u,v in pairs(n):pair_test(s,h,u,v)
        a=normalized(s,r.randrange(n));w=r.sample(range(n),n)
        q=[[a[i][j] for j in w] for i in w]
        for p,z in ((None,None),(3,5),(7,7)):
            assert mark_table(q,p,z)==mark_table(s,p,z)
        block_test(r,r.randint(3,9),r.randint(1,4))
    print('direct cycles, T.3, T.5, T.8, odd parity representatives checked',i+1)
    for n in range(3,7 if quick else 8):
        reps=list(class_reps(n))
        assert len(reps)==[0,0,0,2,3,7,16,54][n]
        for pq in ((1,1),(3,3),(3,5),(None,None)):
            rec=Counter(mark_table(x,*pq) for x in reps)
            for s in reps:
                t=mark_table(s,*pq)
                if len(set(t[0]))==n:assert rec[t]==1
            print(n,*pq,len(reps),len(rec),sum(v==1 for v in rec.values()))
    print('PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--quick',action='store_true')
    go(p.parse_args().quick)
