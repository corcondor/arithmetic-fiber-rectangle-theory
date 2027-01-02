"""Bosonic multiplicities, two CM kernels, exact and p-adic readouts.

Original questions by Yuta Shibahara (corcondor).
Joint research by Yuta Shibahara and AI. Python >= 3.10, stdlib only.
"""
from fractions import Fraction as F
from math import comb, gcd, lcm, prod, isqrt
from pathlib import Path
from itertools import product
import importlib.util

from cm_primes import kernel, quotient, j_series, multiply

if not __debug__:
    raise RuntimeError("Leave assertions enabled")
base = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ncv_trace", base/"thirteenth"/"trace.py")
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)


def exact(a, b):
    c, r = divmod(a, b)
    assert r == 0
    return c


def invert(v):
    t = v[:]
    t[0] = 0
    for i in range(1, len(t)):
        u = t[i]
        t[i] = exact(u, i)
        for j in range(2*i, len(t), i):
            t[j] -= u
    return t


def first_levels(c, n):
    """Direct product of independent Bose factors up to energy n."""
    z = [1]+[0]*n
    for k in range(1, n+1):
        b = [0]*(n+1)
        for j in range(n//k+1):
            b[j*k] = comb(c[k]+j-1, j) if j else 1
        z = multiply(z, b)
    return z


def primes(n):
    return [p for p in range(2, n+1) if all(p % d for d in range(2, isqrt(p)+1))]


def modes(n):
    J = j_series(n)
    v, u = (kernel(J, c) for c in (1728, 0))
    for c, y in ((1728, v), (0, u)):
        assert y == quotient(n, c)
    x = invert([0]+[exact(t, 24) for t in v[1:]])
    y = invert([0]+[exact(t, 24) for t in u[1:]])
    assert x[1:4] == [41, 11948, 4265001] and y[1:4] == [-31, 3344, -512031]
    assert gcd(*(41*y[i]+31*x[i] for i in (2, 3))) == 12
    assert all((a-b) % 12 == 0 for a, b in zip(x, y))
    assert all(11948*abs(y[k]) < 3344*x[k] for k in range(3, n+1))
    assert F(31, 41)*F(300, 504)**2*F(300, 299)*F(503, 502) < F(3344, 11948)
    # Closed cone and lattice along a+b=m, a=k/12.
    tests = 0
    for m, k in product(range(-10, 31), range(-48, 240)):
        a, b = k, 12*m-k
        expected = (41*a >= 31*b and 11948*a+3344*b >= 0)
        assert expected == all(a*z+b*w >= 0 for z, w in zip(x, y))
        tests += 1
    w = [0]+[exact(13*v[j]+17*u[j], 144) for j in range(1, n+1)]
    c = invert(w)
    assert c == [exact(13*s+17*t, 6) for s, t in zip(x, y)]
    assert all(t > 0 for t in c[1:]) and c[1:4] == [1, 35362, 7790081]
    for t in range(1, 6):
        cc = [exact((26+31*t)*z+(34+41*t)*h, 12) for z, h in zip(x, y)]
        assert cc[1] == 1 and all(cc[j] > c[j] for j in range(2, n+1))
    # Part XIV's Hecke normalization has negative second coefficient.
    assert exact(3503*v[2]-6*(v[4]+2*v[1]), 24) == -41029450179
    ps = primes(n)
    tests2 = 0
    for p in ps:
        h = p
        while h <= n:
            for j in range(1, n//h+1):
                assert (w[j*h] - w[j*h//p]) % h == 0
                tests2 += 1
            assert w[h] % p == 1
            h *= p
    m = 36
    z = first_levels(c, m)
    assert all(i*z[i] == sum(a*b for a, b in zip(w[1:i+1], z[i-1::-1]))
               for i in range(1, m+1))
    # Z^144 (q*(j-1728))^13 (q*j)^17 = 1.
    j = J[:m+1]
    f = j[:]
    f[1] -= 1728
    a = [1]+[0]*m
    for s, h in ((z, 144), (f, 13), (j, 17)):
        for _ in range(h):
            a = multiply(a, s)
    assert a == [1]+[0]*m
    print("Integral modes checked to", n, "lattice pairs", tests, "congruences", tests2)
    print("k, square, hexagonal, minimum, log derivative, partition coefficient")
    for i in range(1, 7):
        print(i, x[i], y[i], c[i], w[i], z[i])
    print("Independent canonical product through", m, "OK")
    return J, v, u, w


def small(r):
    """Centered grid with one additional Catalan term for depths 1..4."""
    def phi(coords):
        if len(coords) == 2:
            return (coords[1]-coords[0])**4
        s = 0
        for i, a in enumerate(coords):
            t = (a-coords[i-1])**2 - (coords[(i+1) % len(coords)]-a)**2
            s += t*phi(coords[:i]+coords[i+1:])
        return s
    h = r-1
    degree = (2*r+2)*h
    values = []
    for z in range(degree+1):
        a = [sum(comb(2*k, k)//(k+1)*F(2*i-r, 2)**(k+1)*z**k
                 for k in range(h+1)) for i in range(r+1)]
        values.append(phi(a))
    # Newton interpolation in the binomial basis.
    b = [F(0)]*(degree+1)
    col = [F(1)]
    for j in range(degree+1):
        for i, x in enumerate(col):
            b[i] += x*values[0]
        values = [v-u for u, v in zip(values, values[1:])]
        col = [(x-j*y)/(j+1) for x, y in zip([F(0)]+col, col+[F(0)])]
    assert not any(b[:h]) and not any(b[h+1::2])
    ans = b[h::2]
    if h % 2:
        ans.append(F(0))
    return ans


def direct(pol, scale, lam, center, j, kernel, end):
    # Direct composition V_c P(1728+lam*(j-c)), with the finite principal part.
    d = len(pol)-1
    a = [exact(z.numerator*scale, z.denominator) for z in pol]
    b = [e*lam for e in j[:end+d+1]]
    b[1] += 1728-lam*center
    g = [0]*(end+d+1)
    # Horner's rule with a moving principal part. Keep end+remaining powers.
    g[0] = a[d]
    for k in range(d-1, -1, -1):
        g = multiply(g, b)
        g[d-k] += a[k]
    return multiply(kernel[:end+d+1], g)


def limits(j, v, u, w, n=96):
    print("depth, d, L_r, scaled response residues mod 41 and 31, errors through n")
    for r, L, _ in tr.lie(10):
        b = small(r) if r < 5 else tr.centered(r)
        R = tr.trace(b)
        tr.three_markings(b, R)
        d = len(R)-1
        assert b[0] == L == sum(c*1728**k for k, c in enumerate(R))
        D = lcm(*(x.denominator for x in R))
        assert d+n < len(j)
        radical = prod(primes(d))
        loss = 24*D*lcm(*range(1, d+1))
        outputs = []
        for lam in (1, 24*D*radical):
            h = direct(R, D, lam, 1728, j, v, n)
            k = direct(R, D, lam, 0, j, u, n)
            assert h[d] == k[d] == D*L
            t = [F(13*x+17*y, 144*D) for x, y in zip(h, k)]
            assert t[d] == F(5*L, 24)
            for i in range(-d, n+1):
                if i == 0:
                    continue
                err = t[i+d] - (L*w[i] if i > 0 else 0)
                assert (err*(loss if lam == 1 else 1)/i).denominator == 1
                if lam == 1 and i > 0:
                    # Check the original kernel too, with no change of index.
                    assert ((h[d+i]-D*L*v[i])*lcm(*range(1, d+1))) % i == 0
            if lam != 1:
                for p in (41, 31):
                    assert w[p] % p == 1
                    outputs.append(int(t[d+p]) % p)
                    assert outputs[-1] == L % p
        print(r, d, L, *outputs, n)


if __name__ == "__main__":
    limits(*modes(256))
    print("All exact tests passed.")
