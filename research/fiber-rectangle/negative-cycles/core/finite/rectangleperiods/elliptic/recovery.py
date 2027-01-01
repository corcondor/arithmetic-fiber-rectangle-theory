"""Independent symbolic and finite checks of recovery.md."""
from pathlib import Path
import sys
import sympy as s
from sympy.polys.rings import ring
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check import grid

if not __debug__:
    raise RuntimeError("Enable assertions")
R,B,C,D,x=ring("B,C,D,x",s.ZZ)
pts=[i+i**2*x+B*i**3*x**2+C*i**4*x**3+D*i**5*x**4 for i in range(6)]
F=grid(3,5,5,pts)
jet=sum(v*B**i*C**j*D**k for (i,j,k,n),v in F.items() if n==4)
assert not any(n<4 for i,j,k,n in F)
print("depth 5 =",jet)
t,b,c,d,z=s.symbols('t B C D z')
g=256*(z*z-z+1)**3/(z*z*(1-z)**2)
def inv(a):
    y=[1]
    for k in range(1,len(a)):
        y.append(-sum(a[i]*y[k-i] for i in range(1,k+1)))
    return y
def mul(a,y):
    return [sum(a[i]*y[k-i] for i in range(k+1)) for k in range(len(a))]
def jjet(a,c0):
    lam=mul([c0**(j+1)*v for j,v in enumerate(a)],inv(a))
    u=sum(v*t**j for j,v in enumerate(lam) if j)
    P=s.Poly(sum(v*u**j for j,v in enumerate(s.series(g.subs(z,z+c0),z,0,len(a)).removeO().as_poly(z).all_coeffs()[::-1])),t)
    return [s.expand(P.nth(i)) for i in range(len(a))]
fs=[1,1,b,c,d]
j2=jjet(fs,2)
jm=jjet(fs,-1)
print("J2 =",j2)
print("Jminus =",jm)
assert s.expand(jet.as_expr()-s.Rational(11,864)*j2[3]**2-512*j2[3]-34947072+1056*jm[4])==0
assert s.diff(jm[4],c)==10368
assert s.diff(j2[3],b)==31104
assert s.factor(jet.as_expr().subs({b:2,c:5+s.Rational(107,33)}))==0
for l in (2,3,4,5,6):
    def v7(x):
        return next(k for k in range(4) if x%7**(k+1)) if x%2401 else 4
    P=s.Poly(256*(z*z-z+1)**3-s.Rational(g.subs(z,l))*z*z*(1-z)**2,z,domain=s.QQ)
    P=s.Poly(P.clear_denoms()[1].as_expr().subs(z,z+l),z)
    n=next(i for i in range(1,7) if v7(int(P.nth(i)))==0)
    print("lambda mod 7",l,"order",n)
    assert n==(3 if l in (3,5) else 2)
print("grid, two triples and exact vanishing perturbation passed")
