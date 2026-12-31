"""13-spin paths joined into signed closed walks. Standard library only."""
import contextlib,io
from fractions import Fraction as F
from itertools import product
from math import prod
with contextlib.redirect_stdout(io.StringIO()):
    from check import j,tw
if not __debug__:raise ValueError("Keep assertions enabled")
sectors=(((1,7,1),(-4,0,4)), ((4,1,4),(-2,0,2)))
N=9
# Count vectors replace subsets of the same charge profile.
nodes=[(sector,state) for sector,(sizes,_) in enumerate(sectors)
       for state in product(*(range(n+1) for n in sizes))]
def make(z):
    B={}
    for a in nodes:
        sign,v=a
        sizes,charge=sectors[sign]
        k=sum(v)
        B[a]={}
        if k==N:
            for next_sign in (0,1):
                B[a][next_sign,(0,0,0)]=F((-1)**next_sign)
            continue
        for i,n in enumerate(sizes):
            if v[i]==n:continue
            new=tuple(v[j]+(i==j) for j in range(len(v)))
            S=sum(x*y for x,y in zip(new,charge))
            D=(k+1)*(N-k-1)
            B[a][sign,new]=F(n-v[i],N-k)*(F(D,D+z*S) if D else 1)
    return B

def tracepowers(B):
    out=[0]*21
    for start in B:
        h={start:F(1)}
        for r in range(1,len(out)):
            u={}
            for a,c in h.items():
                for b,x in B[a].items():u[b]=u.get(b,0)+x*c
            out[r]+=u.get(start,0)
            h=u
    return out
# Independent path expansion in z: coefficients through fourth order.
def series():
    v={(s,(0,0,0)):[(-1)**s,0,0,0,0] for s in (0,1)}
    for t in range(1,N+1):
        u={}
        for (s,a),f in v.items():
            sizes,charge=sectors[s]
            for i,n in enumerate(sizes):
                if n==a[i]:continue
                b=tuple(x+(i==j) for j,x in enumerate(a))
                D=t*(N-t)
                S=sum(x*y for x,y in zip(b,charge))
                r=F(-S,D) if D else 0
                h=u.setdefault((s,b),[0]*5)
                for k in range(5):
                    h[k]+=F(n-a[i],N-t+1)*sum(f[k-e]*r**e for e in range(k+1))
        v=u
    return [sum(f[k] for f in v.values()) for k in range(5)]
def leg(c,V,k):
    # -[q t^(10k)] log det H_g(tB,q) = c_g(10k) tr B^(10k)
    return c[10*k]*V[10*k]
V=tracepowers(make(1))
gap=F(1111311706387,11237826600000)
assert V[10]==10*gap and V[20]==10*gap**2
assert all(not V[i] for i in range(1,21) if i%10)
assert not any(tracepowers(make(0)))
C=series()
beta=F(73177997993,752781496320000)
assert C[:4]==[0]*4 and C[4]==8*beta*48
print("compressed states",len(nodes))
print("F(1), [z^4] F:",gap,C[4])
for name,c in (("1A",j),("2B",tw)):
    print(name,"c(10), c(20):",c[10],c[20])
    print(" -[t^10 q] log Z at z=1:",leg(c,V,1))
    print(" -[t^20 q] log Z at z=1:",leg(c,V,2))
    print(" -[t^10 q z^4] log Z:",10*c[10]*C[4])
    assert leg(c,V,1)==10*c[10]*gap
    assert leg(c,V,2)==10*c[20]*gap**2
print("PASS")
