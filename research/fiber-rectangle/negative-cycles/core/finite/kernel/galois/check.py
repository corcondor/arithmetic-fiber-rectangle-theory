"""Symbolic checks for the Galois argument. Requires SymPy 1.14 or later."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")

e, t, v, r, k, a, b = s.symbols("e t v r k a b")
F = s.Function("F")(r, k)
J = F.diff(r) + b*F


def D(f):
    return v/(2*t)*s.diff(f,t) + t*r*s.diff(f,v)


def T(f):
    return (D(f) + e*(s.diff(f,r) - s.Rational(4,3)*t**3*s.diff(f,k)
                      + b*f)/(2*t) + e**2*s.diff(f,v))


def P(f):
    return s.expand(2*T(T(t*t*T(f)))-r*t*T(f)+2*a*(v*T(T(f))+2*(e**2+t*r)*T(f)))


def check(expr, alpha, deg, expect):
    raw = P(expr).subs(a, alpha).coeff(e,deg)
    rem = s.expand(raw.subs(v**2, k+s.Rational(4,3)*r*t**3)-expect)
    assert rem == 0, rem


check(F, 0, 0, 0)
check(F, 1, 0, 0)
check(F/t**2, 1, 0, 0)
check(F, 0, 1, -k*J/(4*t**3)-r*J/3-8*k*F.diff(k)/3-50*r*t**3*F.diff(k)/9)
check(F, 1, 1, -3*k*J/(4*t**3)+r*J-4*k*F.diff(k)-10*r*t**3*F.diff(k))
check(F/t**2, 1, 1, 3*k*J/(4*t**5)-F/t**2-2*r*t*F.diff(k)/3)
check(t*v, 0, 0, -k**2/(4*t**3)+19*r*k/3+125*r*r*t**3/9)
check(t*v, 1, 0, -3*k**2/(4*t**3)+11*r*k+25*r*r*t**3)
check(v/t**2, 1, 0, -r*k/(2*t**3)-2*r*r/3)
check(v/t, 1, 0, 3*k**2/(4*t**5)+5*r*r*t/3)
print("weighted operators, both dual parameters OK")

y = s.Function("y")(r)
m, x, u, z = s.symbols("m x u z")
def deriv(f):
    return f.diff(r)+v*f.diff(t)+(2*t+2*r*t*t)*f.diff(v)


def op(f):
    return deriv(f)/(2*t)


L = 4*t*(2*op(op(t*t*op(y)))-t*r*op(y)-m*y)
assert s.expand(L-y.diff(r,3)-v*y.diff(r,2)/t-(2-v*v/t**2)*y.diff(r)+4*m*t*y)==0
assert s.expand((3*(-2)+2)*(-m-s.Rational(1,2))-2-4*m)==0
print("monic third-order operator and exponential power OK")

A = -2/x-3*z/v**2
C = -1/(2*v**3)-3*z/(x*v**2)
Ap = A.diff(x)+z/v*A.diff(v)+(1/(2*v)+(z-1)/(2*x))*A.diff(z)
B = s.expand((Ap+A*A+C).subs(z,u*v**2))
assert s.expand(B-6/x**2-15*u**2-15*u/(2*x)-3/(2*x*v**2)+2/v**3)==0
assert s.expand(-3*B.diff(v)-9/(x*v**3)+18/v**4)==0
print("order-five Jacobian coefficient OK")
