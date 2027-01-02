"""Exact polynomial and formal coefficient checks for bridge.md."""
from math import comb, factorial
from pathlib import Path
import sys
import sympy as s
from sympy.polys.rings import ring
if not __debug__:
    raise RuntimeError("Enable assertions.")
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root if (root/'check.py').is_file() else root/'src'))
from check import grid

x,y,z,p,q,A,B,t,r,u,v=s.symbols('x y z p q A B t r u v')
phi=lambda x,y:x*y*(x-y)*(x+y)*(x+2*y)*(2*x+y)
J=lambda r:256*(1-r+r**2)**3/(r**2*(1-r)**2)
beta=(v-u)/(v+u)
D=u*v*(u+v)
assert s.cancel(J((u+v)/u) - 1728 - 64*phi(u,v)**2/D**4)==0
assert s.cancel(J((u+v)/u) - 64*(3+beta**2)**3/(1-beta**2)**2)==0
assert s.expand(grid(3,5,2,[0,u,u+v])-phi(u,v))==0
F=grid(3,5,3,[0,x,x+y,x+y+z])
expected=((x*x-y*y)*phi(x+y,z)+(y*y-z*z)*phi(x,y+z)
    +((x+y+z)**2-x*x)*phi(y,z)+(z*z-(x+y+z)**2)*phi(x,y))
assert s.expand(F-expected)==0
jets=s.Poly(F.subs({x:1+p*t,y:1,z:1+q*t}),t)
assert jets.nth(0)==0 and jets.nth(1)==96*p+96*q
assert s.expand(jets.nth(2)-212*(p+q)**2-36*(p-q)**2)==0
a,b,c=[1+(2*i+1)*A*t+(3*i*i+3*i+1)*B*t**2 for i in range(3)]
L=s.expand(F.subs({x:a,y:b,z:c})).coeff(t,2)
assert L==576*A**2+576*B
j=s.series(J((a+b)/a),t,0,4).removeO().expand()
assert j.coeff(t,0)==1728 and j.coeff(t,1)==0
assert s.expand(j.coeff(t,2)-3*L-1728*(2*A**2-B))==0
assert s.expand(54*A*L-10*A*j.coeff(t,2)-j.coeff(t,3))==0
R=(a+b)*(b+c)/(b*(a+b+c))
R2=s.series(R,t,0,3).removeO().expand().coeff(t,2)
J4prime=s.diff(J(r),r).subs(r,s.Rational(4,3))
assert J(s.Rational(4,3))==s.Rational(35152,9)
assert J4prime==-s.Rational(47320,3)
assert s.expand(L-s.Rational(2,9)*j.coeff(t,2)+s.Rational(162,5915)*J4prime*R2)==0
print("Depth-three jet and both j identities verified.")
print("L_3 =", L, " J_2 =", j.coeff(t,2), " J_3 =", j.coeff(t,3))
print("Finite 4-point j and derivative:",J(s.Rational(4,3)),J4prime)

N=15
def mul(a,b):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(N+1)]
def inv(a):
    assert a[0]==1
    b=[1]
    for j in range(1,N+1): b.append(-sum(a[i]*b[j-i] for i in range(1,j+1)))
    return b
def imbalance(f):
    f2=[f[i]*2**i for i in range(N+1)]
    return [i-j for i,j in zip(w,mul(f,inv(f2)))]
def invariant(f):
    z=imbalance(f)
    v=mul(z,z)
    H=mul(z,mul([9*i-j for i,j in zip(w,v)],inv([i-j for i,j in zip(w,v)])))
    return [64*i+1728*j for i,j in zip(mul(H,H),w)]
w=[1]+[0]*N
C=[comb(2*n,n)//(n+1) for n in range(N+1)]
j0=invariant(C)
assert all(x>0 and x%64==0 for x in j0[2:])
print("J_0 through J_8, Catalan grid:", j0[:9])
c=[s.Integer(1)]
z=imbalance(C)
for n in range(1,N+1):
    c.append(-sum(z[i]*2**(n-i)*c[n-i] for i in range(1,n+1))/(2**n-1))
assert c[:3]==[1,-1,-s.Rational(2,3)] and invariant(c)==j0
print("Opposite branch coefficients:",c[:5])
for m in range(5,N+1):
    C1=C.copy()
    C1[m-2]+=1
    change=invariant(C1)[m-1]-j0[m-1]
    assert change==10368*(2**(m-2)-1)
    if m<=6:
        vals=[]
        for fs in (C,C1):
            T,X=ring("X",s.ZZ)
            pts=[sum(fs[j]*i**(j+1)*X**j for j in range(m)) for i in range(m+1)]
            vals.append(grid(3,5,m,pts).get((m-1,),0))
        assert (vals[1]-vals[0])*m==-12*(3*m-4)*factorial(m-1)**2*factorial(m+1)
print("Highest j-coefficient change verified at depths 5..15.")
print("Bracket response on actual grids verified at depths 5 and 6.")
