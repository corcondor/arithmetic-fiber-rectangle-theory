"""13 spins. Pure Python, exact integers and fractions, no input tables."""
from fractions import Fraction as Q
from itertools import product, combinations, permutations
from collections import Counter,defaultdict
from functools import lru_cache

if not __debug__: raise ValueError('Enable assertions')
N=9
def make(sign):
    return [s for s in product((1,-1),repeat=4) if s[0]*s[1]*s[2]*s[3]==sign]+[(-1,)*4]
def cycles(T):
    a=[[0]*13 for _ in range(13)]
    for i,j in combinations(range(13),2):
        a[i][j]=a[j][i]=(-1 if j<4 else 1 if i>=4 else T[j-4][i])
    res=[]
    for k in range(3,7):
        b=0
        for S in combinations(range(13),k):
            for w in permutations(S[1:]):
                if w[0]>w[-1]:continue
                s=a[S[0]][w[0]]*a[S[0]][w[-1]]
                for i in range(1,len(w)):s*=a[w[i-1]][w[i]]
                if s<0:b+=1
        res.append(b)
    return res
def charges(T):
    hist={tuple(sorted(sum(x*y for x,y in zip(s,col)) for col in T))
          for s in product((1,-1),repeat=4) if not sum(s)}
    assert len(hist)==1
    return hist.pop()
# Recurrence on charge multiplicities. Evaluate function or expand series.
@lru_cache(None)
def path(q,z=None,d=8):
    N=len(q)
    vals,counts=zip(*sorted(Counter(q).items()))
    @lru_cache(None)
    def go(c):
        k=sum(c)
        if not k:return [Q(1)]+[Q(0)]*d if z is None else Q(1)
        b=sum(x*y for x,y in zip(vals,c))
        r=Q(b,k*(N-k)) if k<N else 0
        out=[Q(0)]*(d+1) if z is None else Q(0)
        for j,m in enumerate(c):
            if m==0:continue
            v=go(c[:j]+(m-1,)+c[j+1:])
            if z is None:
                for t in range(d+1):out[t]+=Q(m,k)*v[t]
            else:out+=Q(m,k)*v
        if z is None:
            for t in range(1,d+1):out[t]-=r*out[t-1]
            return out
        return out/(1+r*z)
    return go(counts)
P,M=make(1),make(-1)
bp,bm=cycles(P),cycles(M)
assert bp==[114,944,7260,50320] and bm==[114,944,7260,50272]
p,m=charges(P),charges(M)
print('cycles',bp,bm)
print('charges',p,m)
b=bp[-1]-bm[-1]
def F(z):return path(p,z)-path(m,z)
gamma=F(Q(1))
assert path(p,Q(1))==Q(5975048369,2766234240)
assert path(m,Q(1))==Q(1403777108647,681080400000)
print('gap difference/A9',gamma)
c=[x-y for x,y in zip(path(p),path(m))]
print('delta c4, c6',c[4],c[6])
assert all(c[j]==0 for j in (0,1,2,3,5,7))
beta=(4*path((1,-1)+(0,)*7)[4]-path((1,-1,1,-1)+(0,)*5)[4])/4
assert c[4]==8*beta*b and beta>0 and c[6]
print('beta9',beta,'A4(rho)',c[4]/120,'A6(i)',c[6]/252)
# Independent theta computation. Y=exp(i*u*X), q=exp(2*pi*i*tau).
# Numerator from the Fourier sine expansion, after division by sin(u*X/2).
B=16
def theta_log():
    P={r*(r+1)//2: {k:(-1)**r for k in range(-r,r+1)}
       for r in range(1,B+1) if r*(r+1)//2<=B}
    L=[{}]
    for n in range(1,B+1):
        a=defaultdict(Q,P.get(n,{}))
        for j,t in P.items():
            if j>=n:continue
            for r,x in t.items():
                for k,y in L[n-j].items():a[k+r]-=Q(n-j,n)*x*y
        L.append({r:Q(x) for r,x in a.items() if x})
    for v in L[1:]:v[0]=v.get(0,0)-sum(v.values())
    return L
L=theta_log()
for n in range(1,B+1):
    assert all(L[n].get(k,0)==(-Q(1,abs(k)) if n%k==0 else 0)
               for k in range(-n,n+1) if k)
    assert sum(L[n].values())==0
    for j in (4,6,8):
        A=sum(a*k**j for k,a in L[n].items())*(-1)**(j//2)*c[j]
        assert A==-2*(-1)**(j//2)*c[j]*sum(d**(j-1) for d in range(1,n+1) if n%d==0)
    D=-Q(n,2)*sum(a*F(Q(k,n)) for k,a in L[n].items())
    assert D==sum(d*F(Q(1,d)) for d in range(1,n+1) if n%d==0)
    if n==1:assert D==gamma
    if n in [2,3,5,7,11,13]:
        assert D==gamma+n*F(Q(1,n))
        print('p / p^3(Dp-D1) / target',n,float(n**3*(D-gamma)),float(c[4]))
# Obtain E4, E6 from the two CM calibrations and reconstruct j.
def eisen(k,CM):
    return [1]+[-sum(a*r**k for r,a in v.items())*(-1)**(k//2)*c[k]/CM for v in L[1:]]
e4=eisen(4,c[4]/120)
e6=eisen(6,c[6]/252)
def mul(a,b):
    return [sum(a[k]*b[n-k] for k in range(n+1)) for n in range(B+1)]
g=mul(mul(e4,e4),e4)
den=[(a-b)/Q(1728) for a,b in zip(g,mul(e6,e6))]
assert den[:2]==[0,1]
j=[]
for n in range(B):j.append(g[n]-sum(den[d+1]*j[n-d] for d in range(1,n+1)))
assert j[:6]==[1,744,196884,21493760,864299970,20245856256]
print('q j from theta and gap moments',list(map(int,j[:6])))
print('PASS')

