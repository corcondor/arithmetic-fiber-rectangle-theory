"""Checks for Sharp.tex. Exact identities, and examples separate from the proof."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
import sys
import sympy as s
from sympy.polys.rings import ring

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from check import grid, recurrence
from depth3 import expansion

d,e,X,Y,P,Q=s.symbols("d e X Y P Q")
T=e-d
h=s.Rational(5,2)
Z=T*(T-h)
U=(e+d-h)*(e-2*d*P)+d*(2*d-h)*Q
V=2*d*(T-h)*P+d*(T+5)-Z
W=d*(d+h)*(Q-1)-4*d*T-Z
K=6*(d*(X-1)*(Q*Y-1)-2*d*(Y-1)*(P*X-1)+e*(X-1)*(Y-1))
assert s.expand(expansion(d,e,X,Y,P,Q)-3*K-4*(X*Y*U+X*V+Y*W+Z))==0
assert s.expand(U-d*((2*d-h)*(1-2*P+Q)-2*T*P)-3*d*T-Z)==0
for k,y in [(U,4*d*d-15*d-1),(V,3*d+1),(W,8*d*d+12*d+1)]:
    assert s.expand(k.subs({e:d+2,P:4,Q:9})-y)==0
assert U.subs({d:2,e:6,P:16,Q:81})==-76 and W.subs({d:2,e:6,P:16,Q:81})==682
print("Identity (3), T=2, d=2 and T=4: PASS")
def K0(d,e):
    return 6*(d*(2**d-1)*(3**e-1)-2*d*(3**d-1)*(2**e-1)+e*(2**d-1)*(3**d-1))
def bracket(a,b,m,f):
    R,t=ring('t',s.QQ)
    pts=[sum(t**j*F(f[j])*i**(j+1) for j in range(m)) for i in range(m+1)]
    return F(str(grid(a,b,m,pts).get((m-1,),0)))
n=0
for d in range(2,49,2):
    for e in range(2,49,2):
        if d==e: continue
        K=K0(d,e)
        L=recurrence(d+1,e+1,3)[-1]
        assert (K==576 and L==3*K) if (d,e)==(2,4) else (K>576 and L>3*K)
        if max(d,e)<=12:
            for A,B in ((0,1),(1,-1),(1,2),(-3,5),(F(1,3),F(-1,5))):
                assert bracket(d+1,e+1,3,[1,A,B])==L*A*A+K*(B-2*A*A)
                n+=1
print("Weight pairs:",24*23, "direct deformed grid checks:",n)
C=[comb(2*i,i)//(i+1) for i in range(8)]
assert bracket(3,5,5,C)==35500032
C[3]+=F(107,33)
assert [bracket(3,5,m,C) for m in range(2,6)]==[-36,1728,144000,0]
print("Deformed grid with a zero at depth 5: PASS")
c=[1,1,2]
eta=[0,1,4]
for n in range(3,6):
    D=2**n-1
    H=sum(eta[i]*2**(n-i)*c[n-i] for i in range(1,n))
    candidates=[H//D+j for j in (1,2,3)]
    vals=[bracket(3,5,n+2,c+[k,0]) for k in candidates]
    m=n+2
    slope=-12*(3*m-4)*s.factorial(m-1)**2*s.factorial(m+1)/m
    assert all(vals[i+1]-vals[i]==slope for i in range(2))
    assert sum(v!=0 for v in vals)>=2
    k=next(k for k,v in zip(candidates,vals) if v)
    c.append(k)
    eta.append(k*D-H)
    assert 1<=eta[-1]<=3*D
    print("m =",m,"admissible candidates",candidates,"brackets",*[int(z) for z in vals])
