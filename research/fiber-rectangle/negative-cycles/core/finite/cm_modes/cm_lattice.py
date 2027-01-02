"""CM orbit weights, finite integrality, and the first three singular moduli.

Questions by Yuta Shibahara (corcondor). Joint research by Yuta Shibahara
and AI. Python >=3.10. Exact integers and rationals throughout.
"""
from fractions import Fraction as F
from math import comb, gcd, lcm, prod
from cm_primes import kernel, j_series, multiply, quotient, sigma
from cm_modes import exact, invert, primes

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def arithmetic(n=128):
    def D(s, k):
        return [v*i**k for i, v in enumerate(s)]

    def add(a, b, c):
        return [u+c*v for u, v in zip(a, b)]

    s = sigma(1, n)
    unit = [1]+[0]*n
    d1, d2, d3, d4 = (D(s, k) for k in range(1, 5))
    tau = multiply(add(unit, s, -24), d4)
    tau = add(add(tau, multiply(d1, d3), 384), multiply(d2, d2), -432)
    e4 = add(unit, sigma(3, n), 240)
    e6 = add(unit, sigma(5, n), -504)
    e43 = multiply(multiply(e4, e4), e4)
    assert add(e43, multiply(e6, e6), -1) == [1728*a for a in tau]
    j = j_series(n)
    assert multiply(j, tau) == [0]+e43[:-1]
    g = [1]
    for i in range(1, n+1):
        g.append(e4[i]-sum(v*w for v, w in zip(e6[1:i+1], reversed(g))))
    assert multiply(g, quotient(n, 0)) == unit
    G = [0]+[exact(v, 24) for v in g[1:]]
    for p in (2, 3):
        assert all((a-b) % p == 0 for a, b in zip(G, s))
        assert all((G[i]-(G[i//p] if i % p == 0 else 0)-tau[i]) % p == 0
                   for i in range(1, n+1))
    for p in primes(2000)[2:]:
        m = (p-1)//2
        exps = [(a, (m-2*a)//3) for a in range(m//2+1) if (m-2*a) % 3 == 0]
        assert exps and 1728 % p
        assert all(m+a == 3*(a+b) and m-b == 2*(a+b)
                   and 1 <= a+b <= m//2 for a, b in exps)
    print("Niebur, coordinate and small prime identities through", n)
    print("Degree bounds for weights p-1 through p=1999 OK")


def mul(a, b, mod):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x % mod:
            for k, y in enumerate(b):
                out[i+k] += x*y
    return [x % mod for x in out]


def power(a, n, mod):
    v = [1]
    while n:
        if n & 1:
            v = mul(v, a, mod)
        n //= 2
        if n:
            a = mul(a, a, mod)
    return v


def integral(M, factors):
    """Frobenius test for U^M = product B_i(x)^e_i with B_i(0)=1."""
    assert M > 0
    f = M
    ps = []
    p = 2
    while p*p <= f:
        if f % p == 0:
            ps.append(p)
            while f % p == 0:
                f //= p
        p += 1
    if f > 1:
        ps.append(f)
    for p in ps:
        mod = p*p
        while M % mod == 0:
            mod *= p
        left = right = [1]
        for B, e in factors:
            assert B[0] == 1
            reduced = power(B, abs(e), mod)
            g = power(reduced, p, mod)
            h = [0]*len(g)
            h[::p] = reduced
            if e < 0:
                g, h = h, g
            left, right = mul(left, g, mod), mul(right, h, mod)
        if left != right:
            return False
    return True


def finite_test():
    assert integral(288, [([1, -1728], -1)])
    assert not integral(576, [([1, -1728], -1)])
    assert integral(800, [([1, -8000], -1)])
    assert not integral(1600, [([1, -8000], -1)])
    den = 3225600
    # The other point is 0, which contributes a factor of 1.
    factors = [([1, -1728], 125), ([1, -8000], -27)]
    for M, expected in ((den, True), (2*den, False), (3*den, False),
                        (5*den, False), (7*den, False)):
        assert integral(M, factors) == expected
    print("Finite integrality test for 288, 576, 800, 1600 OK")
    print("Three points: denominator", den, "accepted, multiples by 2,3,5,7 rejected")


def three(n=144):
    J = j_series(n)
    u, v, t = (kernel(J, j) for j in (0, 1728, 8000))
    y, x, q = map(invert, (u, v, t))
    den = 3225600
    assert den == 2**11 * 3**2 * 5**2 * 7
    assert 27*8000 == 125*1728 and 98+27 == 125
    assert 8000-1728 == 2**7*7**2
    assert 27*8000*(8000-1728) == 420*den
    assert 3*den == 27*358400
    A = [exact(a, 24) for a in y]
    B = [2*exact(a-b, 288)-exact(c-b, 800) for a, b, c in zip(x, y, q)]
    R = [exact(98*a-125*b+27*c, den) for a, b, c in zip(y, x, q)]
    w = [exact(98*a-125*b+27*c, den) for a, b, c in zip(u, v, t)]
    assert A[1:3] == [-31, 3344] and B[1:3] == [2, -31121]
    assert invert(w) == R and w[:3] == [0, 0, 420]
    assert gcd(*R) == 1 and all(a > 0 for a in R[2:])
    first = next(i for i in range(2, n+1) if gcd(*R[:i+1]) == 1)
    assert all(w[i+1] >= 6272*w[i] for i in range(2, n))
    assert all(i*R[i] >= 419*6272**(i-2) for i in range(2, n+1))
    print("Three-point direction, n=2..8", *R[2:9])
    print("First prefix with gcd one", first)
    # Inequalities in the proof of sufficiency, starting at n=3.
    assert F(5,4)*F(3**7, 600**2)+F(504, 600)+F(630*32, 600**2)/(1-F(3**5, 2**5*600)) < 1
    assert F(41*600, 599) < 42
    assert F(420*6270, 6271) > 419
    assert 32*419*6272 > 42*600**2
    assert all(0 < v[i] <= 984*600**(i-1) for i in range(1, n+1))
    assert all(abs(u[i]) <= 744*300**(i-1) for i in range(1, n+1))
    print("m, y, c1, c2, c3, c4, leading shape when y>0")
    tests = 0
    for m in range(-501, 502, 2):
        k = (1+31*m)//2
        # y is the numerator of the coefficient of V_8000, in units 1/358400.
        lo = max(0, -((239+14097*m)//140))
        lo += (-k-lo) % 3
        for j in range(-3, 5):
            b = lo+3*j
            z = exact(b+448*k, 3)
            cc = [m*a+k*d+z*r for a, d, r in zip(A, B, R)]
            assert cc[1:3] == [1, (239+14097*m)//2+70*b]
            assert 358400*(-F(k, 800)+F(27*z, den)) == b
            assert (j >= 0) == (b >= 0 and cc[2] >= 0)
            assert (j >= 0) == (min(cc[1:]) >= 0)
            if j >= 0:
                assert min(cc[3:]) > 0
            tests += 1
            if (j == 0 and m in (-167, -1, 1, 3, 5)) or (j == 1 and m == 5):
                print(m, b, *cc[1:5], F(b, 358400) if b else "square")
    vals = set()
    for m in range(-419, 0, 2):
        k = (1+31*m)//2
        val = (3344*m-31121*k) % 210
        if val == 0:
            assert m == -167
        vals.add(val)
    assert vals == set(range(210))
    assert gcd(958063, 210) == 1
    print(tests, "spectra checked through", n, "and 210/210 second count residues")


if __name__ == "__main__":
    arithmetic()
    finite_test()
    three()
    print("All lattice checks passed.")
