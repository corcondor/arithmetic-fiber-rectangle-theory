"""Recover order polynomials from lattice sums and test the thermal scales.

Yuta Shibahara (corcondor) proposed the motivating CM questions.
Joint research by Yuta Shibahara and AI. Python >=3.10, standard library.
"""
from fractions import Fraction as F
from math import gcd, isqrt
from cm_primes import forms, real_J, S, j_series, kernel, multiply, CLASS_ONE
from cm_modes import exact, invert

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def reduced(a, b, c):
    """Reduce a positive definite form, with a fixed choice on the boundary."""
    t = gcd(a, b, c)
    a, b, c = a//t, b//t, c//t
    d = 4*a*c-b*b
    assert d > 0 and a > 0
    while True:
        z = (a-b)//(2*a)
        c, b = c+z*b+z*z*a, b+2*z*a
        assert -a < b <= a and d == 4*a*c-b*b
        if a <= c:
            return a, abs(b) if a == c else b, c
        a, b, c = c, -b, a


def lattice_sum(orbit, n):
    # Sum J over all sublattices. The imaginary parts cancel in conjugate pairs.
    value = 0
    for a, b, c in orbit:
        for s in range(1, n+1):
            if n % s:
                continue
            t = n//s
            for u in range(t):
                # tau'=(s*tau+u)/t. Pull a*tau^2+b*tau+c back to tau'.
                A, B, C = a*t*t, b*s*t-2*a*t*u, a*u*u-b*s*u+c*s*s
                assert 4*A*C-B*B == n*n*(4*a*c-b*b)
                value += real_J(*reduced(A, B, C))
    m = (value.lo+S//2)//S
    assert m*S-S//10**30 < value.lo <= value.hi < m*S+S//10**30
    return m


def class_poly(d, J):
    """Return coefficients in descending order, exact logarithmic derivative."""
    orbit = list(forms(d))
    h = len(orbit)
    assert h >= 1 and orbit[0][0] == 1
    # Check two more powers than needed for recovery.
    w = [h]+[lattice_sum(orbit, i) for i in range(1, h+3)]
    coeff = [1]
    for i in range(1, h+1):
        coeff.append(exact(-sum(w[k]*coeff[i-k] for k in range(1, i+1)), i))
    powers = [[1]+[0]*(len(J)-1)]
    for _ in range(h):
        powers.append(multiply(powers[-1], J))
    Q = [0]*len(J)
    H = []
    for k in range(h+1):
        a = coeff[k]-Q[k]
        H.append(a)
        for i in range(k, len(J)):
            Q[i] += a*powers[h-k][i-k]
    assert Q[:h+1] == coeff
    assert H[0] == 1
    if d in CLASS_ONE:
        assert H == [1, -CLASS_ONE[d]]
    v = kernel(Q, 0)
    v[0] = h
    assert v[:h+3] == w
    return H, v


def bounds():
    # All scalar estimates used in the existence proof are rational here.
    r = F(1, 220)
    e4 = 1+240*r*(1+11*r+11*r**2+r**3)/(1-r)**5
    assert e4 < F(9, 4)
    t = 24*r/(1-r)**2
    assert e4**3/(1-t) < 13
    assert 220*(13-1)-744 < 3000
    assert 16**2*30**2 < 286000 and F(16, 286000) < F(1, 7200)
    assert F(1, 30)+F(3000, 7200) < F(1, 2)
    assert (F(3, 2)+F(621, 7200))/41+F(20, 7200) < F(1, 23)
    first = 8*(1+F(3000, 7200))/7200
    second = F(8*(536**2+3000), 23*24*7200)
    assert first < F(1, 500) and second < F(3, 5)
    assert F(27, 8)*F(536, 7200) < 1
    # e^x by Taylor sums with a geometric estimate on the tail.
    from cm_primes import pi
    def bounds_exp(a, b):
        s = t = F(1)
        for k in range(1, 80):
            t *= a/k
            s += t
        u = v = F(1)
        for k in range(1, 80):
            v *= b/k
            u += v
        return s, u+v*b/(80-b)
    assert F(31415926, 10**7)*S < pi().lo < pi().hi < F(31415927, 10**7)*S
    for d, lo, hi in ((3, 220, 231), (4, 535, 536), (8, 7200, 7300), (16, 286000, 287000)):
        r = isqrt(d*10**14)
        lower, upper = bounds_exp(F(31415926*r, 10**14), F(31415927*(r+1), 10**14))
        assert lo < lower < upper < hi


def examples(N=64):
    J = j_series(N)
    def scaled(c):
        return [0]+[exact(x, 24) for x in kernel(J, c)[1:]]
    x, y = scaled(1728), scaled(0)
    print("k, D, class number, A, B, modes at 1..3, order polynomial (descending)")
    for k in range(2, 25):
        d = 4*k
        H, v = class_poly(d, J)
        b = ((v[1]-1)*pow(31, -1, 41)+20) % 41-20
        a = exact(1-v[1]+31*b, 41)
        w = [f+a*g+b*l for f, g, l in zip(v, x, y)]
        c = invert(w)
        assert c[1] == 1 and min(c[1:]) > 0
        assert all((w[p]-1) % p == 0 for p in range(2, N+1)
                   if all(p % i for i in range(2, isqrt(p)+1)))
        assert len(H)-1 <= d
        print(k, -d, len(H)-1, a, b, *c[1:4], H)
    print("positive modes through", N, "for 23 discriminants")
    print("Two extra Hecke coefficients for each recovered polynomial OK")


if __name__ == "__main__":
    bounds()
    examples()
    print("All temperature checks passed.")
