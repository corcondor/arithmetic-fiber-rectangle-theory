"""Reconstruction from five derivatives. Polynomial identities over Q.
No sampling of m. The one specialization modulo 7 certifies nonvanishing
of the discriminant of a polynomial, independently of m.
"""
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")

x,w,v,m = sp.symbols("x w v m")
y,p,q,r,z,l = sp.symbols("y p q r z l")


def d(f):
    return f.diff(x)+v/w*f.diff(w)+(1/(2*w)+(v-1)/(2*x))*f.diff(v)


B = sp.factor(w*d(w*d(v)))
R = sp.factor((B+m*y-(x+6*w*v)*p-(4*w**3+6*x*w*v)*q)/(2*x*w**3))


def total(f):
    return sp.cancel(d(f)+p*f.diff(y)+q*f.diff(p)+R*f.diff(q))


S = total(R)
T = total(S)
a = sp.cancel(8*w**3*x**3*(R-r))
b = sp.cancel(16*w**5*x**4*(S-z))
c = sp.cancel(32*w**7*x**5*(T-l))
for f in (a,b,c):
    assert f.is_polynomial()
assert a.coeff(v,2)==2*x
assert sp.degree(c,v)==4
rem = sp.cancel(sp.rem(b,a,v)/w)
L, M = rem.diff(v), rem.subs(v,0)
assert rem.is_polynomial() and v not in L.free_symbols
assert sp.degree(L,w)==3 and sp.degree(M,w)==4 and L.diff(z)==0
assert M.diff(z)==-16*w**4*x**4
assert L.subs(w,0).subs({p:0,q:0})==6*x**2
P = sp.expand(a.coeff(v,2)*M**2-a.coeff(v,1)*M*L+a.subs(v,0)*L**2)
assert P.is_polynomial() and sp.degree(P,w)==9
assert sp.expand(P.coeff(w,9)+8*x**2*(6*q+9*r*x+2*x**2*z))==0
print("quadratic reduction, linear remainder, degree nine OK")
test = {x:1,y:0,p:0,q:0,r:0,z:1}
P0, L0, M0, c0 = [sp.expand(f.subs(test)) for f in (P,L,M,c)]
assert P0.subs(w,0)==-16
A0 = sp.cancel(L0**4*c0.subs(v,-M0/L0))
assert m not in A0.free_symbols | P0.free_symbols
res = sp.Poly(sp.resultant(P0,A0,w),l,modulus=7)
assert res.as_expr()==2*l**9-l**8-2*l**6-l**5+2*l**4+2*l**3-3*l**2-2
assert res.gcd(res.diff()).degree()==0
print("one m-independent specialization, squarefree resultant of degree nine modulo 7 OK")

# (1 + 2Q)(2D+3)B = 5 B
F=2*x*d(B)+3*B
assert sp.cancel(F+2*d(w**3*d(F))-5*B)==0
print("inverse identity for the exceptional B OK")
assert sp.cancel(F-3*x*d(v**2/(2*x))-v**2/(2*x)+x*d(v/x))==0
print("velocity square identity OK")
