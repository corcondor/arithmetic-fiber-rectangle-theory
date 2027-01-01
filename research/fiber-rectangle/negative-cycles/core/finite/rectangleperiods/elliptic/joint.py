"""Finite certificates and small-index regression tests for joint.md. Python 3.10+."""
from pathlib import Path
from math import comb,factorial
from fractions import Fraction
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import recurrence

if not __debug__:
    raise RuntimeError("Enable assertions")

def mul(*fs):
    out=[1]
    for f in fs:
        r=[0]*(len(out)+len(f)-1)
        for j,a in enumerate(f):
            for i,b in enumerate(out): r[i+j]+=a*b
        out=[x%7 for x in r]
    return out
def pw(c,n): return mul(*([[c,1]]*n))
D=mul(pw(-3,5),pw(1,1),pw(2,1))
init=tuple(mul([0,0,-3],pw(-3,4)))
Y=mul([2],pw(-1,3),pw(2,4)) # -3/2=2
def mat(d):
    f=mul(*([Y]*d),pw(-3,30-5*d),pw(1,6-d),pw(2,6))
    return [[f[7*i+d-j] if 0<=7*i+d-j<len(f) else 0 for j in range(7)] for i in range(7)]
MAPS=[mat(d) for d in range(7)]
def act(v,d):return tuple(sum(a*b for a,b in zip(w,v))%7 for w in MAPS[d])
def ev(n):
    v=init
    while n:v=act(v,n%7);n//=7
    return v[0]*pow(D[0],-1,7)%7
def pr(v):return tuple((a*pow(next((x for x in v if x),1),-1,7))%7 for a in v)
L=[pr(init)]
rev={L[0]:0}
for u in L:
    for d in range(7):
        w=pr(act(u,d))
        if w not in rev:
            rev[w]=len(L)
            L.append(w)
T=[[rev[pr(act(u,d))] for d in range(7)] for u in L]
zero=rev[(0,)*7]
S=set(range(len(T)))-{0,zero}
assert len(L)==43 and T[0][0]==0 and set(T[0][1:])<=S
assert T[zero]==[zero]*7 and all(0 not in T[i] for i in S)
print("reachable",len(L),"nonzero after a nonzero digit",len(S))
def step(v):
    return [sum(v[y] for y in w) for w in T]
v=[int(u[0]!=0) for u in L]
for d in range(1,21):
    v=step(v)
    if d<=5:
        assert v[0]==sum(ev(k)!=0 for k in range(7**d))
        print("digits",d,"units",v[0])
w=step(v)
assert min(v[i] for i in S)>0 and v[zero]==0
assert all(6392531*v[i]<10**6*w[i]<6392533*v[i] for i in S)
print("41 componentwise bounds verified: 6.392531 < ratio < 6.392533")
phi=Fraction(161804,100000)
assert phi**2-phi>1 and 7**16<2**45
assert phi**459 < 4**160 and phi**15 < Fraction(61,10)**4
assert Fraction(601,100)**100 *100 < Fraction(63,10)**100
print("comparisons with 4 and 6.3 verified")
def nu(n,p):
    assert n
    u=0
    while n%p==0:
        n//=p
        u+=1
    return u

# Independent grid recursion for the bracket, radical formula for the j series.
M=98
L0=recurrence(3,5,M)
a=[1]+[-2*comb(2*i,i)//(i+1) for i in range(M+1)]
b=[x<<j for j,x in enumerate(a)]
ab=[sum(a[i]*b[j-i] for i in range(j+1)) for j in range(M+2)]
for m in range(5,M+1):
    j=m+1
    H=-ab[j]-6*ab[j-1]+14*a[j-1]-a[j]+28*b[j-1]-7*b[j]
    assert H>0 and H%4==0
    H//=4
    r=m-1
    B=12*(3*m-4)*(m+1)*factorial(r)**3
    den=162*(2**(m-2)-1)
    C=nu(L0[r],2)-2*r-nu(factorial(r),2)
    assert C>=0
    t=nu(m,2)
    e=nu(m-2,2) if t==1 else nu(3*m//4-1,2) if t==2 else 0
    loss=nu(L0[r],2)-nu(B*H,2)+nu(den,2)
    assert loss==C+m.bit_count()-3-e+(2*t-4 if t>=3 else 0)
    if m%7 in (2,3,4,5) and m>=8:
        assert nu(L0[r],7)==0<nu(B,7)-nu(den,7)
    if m in (16,32,49,64,98):
        print("m",m,"v2(L)-v2(diagonal)",loss,"v7(L)-v7(diagonal)",nu(L0[r],7)-nu(B*H,7)+nu(den,7))
for k in (1,2):
    m=49*k
    value,rest=divmod(L0[m-1],4**(m-1))
    f=factorial(m-1)*(m+1)
    t=nu(f,7)
    assert rest==0 and value%7**t==0
    assert (value//7**t)*pow(f//7**t,-1,7)%7==ev(k)
print("integer recurrence and radical checks passed")
