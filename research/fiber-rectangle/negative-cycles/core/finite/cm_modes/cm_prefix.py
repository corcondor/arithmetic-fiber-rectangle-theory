"""CM spectra with arbitrarily long matched initial segments.

Yuta Shibahara (corcondor) proposed the motivating CM questions.
Joint research with AI. Python >=3.10. No floating point calculations.
"""
from math import gcd, lcm, prod, isqrt
from fractions import Fraction as F
from cm_modes import small, direct, tr, invert, exact
from cm_primes import j_series, kernel
from cm_spectra import class_poly

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def solve(rows):
    """Primitive kernel of a full-rank matrix using rational elimination."""
    n = len(rows)
    a = [list(map(F, row)) for row in rows]
    assert all(len(row) == n+1 for row in a)
    for j in range(n):
        i = next(i for i in range(j, n) if a[i][j])
        a[i], a[j] = a[j], a[i]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    vec = [-row[-1] for row in a]+[F(1)]
    scale = lcm(*(x.denominator for x in vec))
    v = [int(scale*x) for x in vec]
    assert gcd(*v) == 1
    assert all(sum(x*y for x, y in zip(row, v)) == 0 for row in rows)
    return v


def powers(H, n):
    """Newton sums of the roots, including the number of roots."""
    v = [len(H)-1]
    for i in range(1, n+1):
        v.append(-sum(x*y for x, y in zip(H[1:], v[:0:-1])) -
                 (i*H[i] if i < len(H) else 0))
    return v


def exp_bounds(d):
    from cm_primes import pi, S
    # pi and square-root bounds on the same grid; take a short Taylor bound.
    root = isqrt(d*10**16)
    a = F((pi().lo*10**8//S)*root, 10**16)
    b = F((pi().hi*10**8//S+1)*(root+1), 10**16)
    def polynomial(x):
        t = z = F(1)
        for j in range(1, 110):
            t *= x/j
            z += t
        return z, t
    assert 0 < a < b < 110
    lo = polynomial(a)[0]
    v, t = polynomial(b)
    hi = v+t*b/(110-b)
    return int(lo), int(hi)+1


def examples():
    J = j_series(64)
    orbits = {d: class_poly(d, J) for d in [*range(8, 41, 4), 96]}
    lower, upper = exp_bounds(96)
    results = {}
    print("N, first nonzero mode, shape, tail certified from")
    for n in range(1, 9):
        fixed = list(range(8, 4*(n+3), 4))
        cols = fixed+[96]
        pol = [orbits[d][0] for d in cols]
        weights = [orbits[d][1] for d in cols]
        rows = list(zip(*weights))
        mult = solve(rows[:n+1])
        assert mult[-1] > 0
        moments = list(zip(*(powers(H, n+1) for H in pol)))
        assert solve(moments[:n+1]) == mult
        f = [sum(x*y for x, y in zip(row, mult)) for row in rows]
        c = invert(f)
        assert f[:n+1] == [0]*(n+1) and c[:n+1] == [0]*(n+1)
        assert min(c[n+1:]) > 0
        assert f[n+1] == sum(x*y for x, y in zip(moments[-1], mult))
        # The exact inequalities of page 43 make the check infinite.
        rho = max(exp_bounds(fixed[-1])[1], 1+isqrt(upper))
        C = sum((len(H)-1)*abs(w) for H, w in zip(pol, mult))
        start = next(i for i in range(n+1, 65)
                     if (i+1)**3*rho < i**3*lower and
                     C*i**3*(rho**i+3000) < mult[-1]*lower**i)
        print(n, c[n+1], mult[-1], start)
        results[n] = (cols, mult)
    return results


def small_pairs():
    # Directly compose the kernels before taking differences, including poles.
    J = j_series(64)
    points = (0, 1728, 8000, 54000, 287496, 16581375)
    profiles = [kernel(J, x) for x in points]
    depths = [1, 2, 3, 4, 5]
    P = {r: tr.trace(small(r) if r <= 4 else tr.centered(r)) for r in depths}
    L = {r: z for r, z, _ in tr.lie(5)}
    count = 0
    print("Rational CM examples, N, depth, scales, last checked coefficient")
    for n in range(1, 5):
        z = points[:n+2]
        div = [prod(x-y for y in z if y != x) for x in z]
        m = lcm(*div)
        coeff = [m//d for d in div]
        w = [sum(c*x for c, x in zip(coeff, row)) for row in zip(*profiles)]
        assert w[:n+1] == [0]*(n+1) and w[n+1] == m
        if n == 1:
            assert coeff == [98, -125, 27]
            assert exact(m, 3225600)*L[3] == 725760
        assert min(invert(w)[n+1:]) > 0
        for r in depths:
            p = P[r]
            while len(p) > 1 and not p[-1]:
                p = p[:-1]
            d = len(p)-1
            if d > n+1:
                continue
            D = lcm(*(a.denominator for a in p))
            for lam in (1, 41, 0, -2):
                h = [direct(p, D, lam, x, J, v, 48) for x, v in zip(z, profiles)]
                for i in range(-d, 49):
                    val = sum(c*a[i+d] for c, a in zip(coeff, h))
                    assert val == D*L[r]*(w[i] if i >= 0 else 0)
                    count += 1
            print(n, r, "1,41,0,-2", 48)
    print(count, "exact coefficients matched")


if __name__ == "__main__":
    examples()
    small_pairs()
    print("All prefix checks passed.")
