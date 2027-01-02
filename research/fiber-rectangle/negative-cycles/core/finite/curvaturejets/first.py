"""Rational identities for one seven-way split. Requires SymPy. No samples of L_m."""
import sympy as s

if not __debug__:
    raise RuntimeError("Enable assertions")
z = s.symbols("z")
def poly(f):
    return s.Poly(f, z, modulus=7)

X = -2*z*(z-3)**5*(z+1)/(3*(z-1)**3*(z+2)**4)
Q = z**2-2*z-2
for name,psi,F,q,good in [
        ("plus shallow", z*(z-2)/(2*(z-3)**2*(z+1)*(z+2)), X, Q, 7),
        ("plus deep", -3*z**2/((z-3)*(z+1)*(z+2)), X, Q, 7),
        ("minus", -2*z/((z-1)*(z+2)), z*(1-z)/(1+z/2)**2, z+1, 4)]:
    results = []
    for i in range(7):
        a,b = map(poly, s.together(psi/F**i).as_numer_denom())
        assert not b.is_zero
        num = poly(sum(int(k)*z**(e//7) for ((e,),k) in (a*b**6).terms() if e%7 == 0))
        if i >= good:
            assert num.is_zero
            continue
        g = num.gcd(b)
        assert not ((num//g)%poly(q)).is_zero
        assert not ((b//g)%poly(q)).is_zero
        results.append(i)
    print(name, "retained:", results)
