"""Gibbs and fixed-energy limits in the minimum CM model at depth three.

Motivating questions by Yuta Shibahara (corcondor). Joint research with AI.
Python >=3.10. Bounds use integer intervals; diagnostics use Decimal.
"""
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from io import StringIO

from cm_primes import S, Box, box, pi, exp_real, sigma
from cm_thermal import data, weighted

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def times(a, x):
    a = F(a)
    return (a.numerator*x)/a.denominator


def divide(a, x):
    """Enclose nonnegative a/x, performing the scaling before division."""
    a = F(a)
    assert a >= 0 and x.lo > 0
    n = S*S*a.numerator
    return Box(n//(a.denominator*x.hi), -(-n//(a.denominator*x.lo)))


def probability_interval(c, h, w, n):
    e = exp_real(2*pi())
    mu = times(F(32005804656275, 50331648), e)+times(F(45518705025, 134217728), e*e)
    assert mu.lo > 437767247*S and mu.hi < 437767248*S
    print("Boundary mean times 10^12, enclosing integers:", mu.lo*10**12//S,
          -(-mu.hi*10**12//S))
    delta = weighted([x-1728*y for x, y in zip(h, w)])
    energy = box(1)
    rate = box(0)
    residual = mu
    records = [(None, box(1), mu)]
    for i in range(1, n+1):
        # c[i] is i times the number of modes.
        k = c[i]//i
        assert k*i == c[i] and delta[i] > 0
        energy = energy*e
        d = delta[i]/k
        residual = residual-divide(delta[i], energy-1)
        assert residual.hi >= 0
        # Enclose -log(probability of no occupancy through i).
        term = energy
        for a in range(1, 2+80//i):
            rate += divide(F(k, a), term)
            term = term*energy
        rate += Box(0, divide(2*k, term).hi)
        prob = exp_real(rate).inv()
        records.append((d, prob, residual))
    def bounds(x):
        x = F(x)
        hi, top = S, 0
        lo, base = 0, 0
        for i, (d, prob, _) in enumerate(records[1:], 1):
            if d <= x:
                break
            hi, top = prob.hi, i
        # On each empty prefix apply Markov to the independent remainder.
        for i, (_, prob, residual) in enumerate(records[1:], 1):
            b = prob.lo*max(0, S*x.numerator-residual.hi*x.denominator)//(S*x.numerator)
            if b > lo:
                lo, base = b, i
        assert 0 <= lo <= hi <= S
        return lo, hi, base, top

    print("power t, bounds on Prob(B <= 10^-t) times 10^9, cutoffs for lower and upper")
    for t in (-9, -6, -3, 0, 5, 10, 20, 30, 40, 45, 50, 55, 60, 70, 80, 100, 120, 140, 160):
        lo, hi, j, k = bounds(F(10)**(-t))
        print(t, lo*10**9//S, -(-hi*10**9//S), j, k)
    for t in range(165):
        lo, hi, j, k = bounds(F(10)**(-t))
        if lo > S//2:
            l = t
        if hi < S//2:
            print("median strictly between 10^-", t, "and 10^-", l)
            break
    d, p, e1 = records[61]
    assert min(t[0] for t in records[1:62]) == d
    assert p.hi < S//2
    err = F(1, 10**155)
    x = d+err
    # Two disjoint sufficient events: no quanta through 61, or exactly
    # one at level 61 with all other levels through 96 unoccupied.
    lower1 = F(p.lo, S)*(1-F(e1.hi, S)/x)
    extra = c[61]//61
    e61 = exp_real(122*pi())
    a = divide(extra, e61)
    _, p2, e2 = records[96]
    lower2 = F(p2.lo*a.lo, S*S)*(1-F(e2.hi, S)/err)
    assert lower1 > 0 and lower2 > 0 and lower1+lower2 > F(1, 2)
    v = int(d*10**154)
    assert int(x*10**154) == v
    print("d61 and median times 10^154 have common floor", v)
    for name, f in [("upper at d61", F(p.hi, S)), ("lower event A", lower1),
                    ("lower event B", lower2), ("lower total", lower1+lower2)]:
        b = int(f*10**10)
        print(name, "times 10^10 in", b, b+1)
    return d


def diagnostics(w, c, h):
    """Exact energy recurrences and a high-precision check of the CM factor."""
    with localcontext() as ctx:
        ctx.prec = 84
        def dec(x):
            return D(x.numerator)/D(x.denominator)
        a = D(13)/72
        p = D(pi().lo)/S
        r = (-2*p).exp()
        e = D(1)+240*sum(D(x)*r**i for i, x in enumerate(sigma(3, 70)))
        u, v = D(1), (D(1)/2).sqrt()
        for _ in range(9):
            u, v = (u+v)/2, (u*v).sqrt()
        assert abs(e-D(3)/4/u**4) < D("1e-76")
        g = (432*r*e)**(-D(13)/144)*(1728*r)**(-D(17)/144)
        # Euler's constant by Euler-Maclaurin with 6 Bernoulli terms.
        k = 500
        gamma = sum(D(1)/i for i in range(1, k+1))-D(k).ln()-D(1)/(2*k)
        for i, b in enumerate((F(1, 6), -F(1, 30), F(1, 42), -F(1, 30),
                               F(5, 66), -F(691, 2730)), 1):
            gamma += dec(b)/(2*i*k**(2*i))
        small = (-a*gamma).exp()*(2*p)**a/g
        print("Diagnostics, E4(i), analytic factor, small-value constant")
        print(*(f"{x:.22f}" for x in (e, g, small)))
        # Canonical and microcanonical means are different finite quantities.
        z = [1]
        diff = [x-1728*y for x, y in zip(h, w)]
        first = sum(dec(x)*r**i for i, x in enumerate(diff))
        second = (1-a)*sum(i*dec(x)*r**i for i, x in enumerate(diff))
        assert D("437767247.08") < first < D("437767247.09")
        print("Fixed energy n, mean excess, n times deviation, limiting deviation")
        for n in range(1, len(w)):
            y, t = divmod(sum(w[i]*z[-i] for i in range(1, n+1)), n)
            assert t == 0 and y > 0
            m = sum(diff[i]*z[-i] for i in range(1, n+1))/y
            if n in (1, 2, 4, 8, 16, 32, 64, 128, 192):
                print(n, f"{dec(m):.8f}", f"{n*(dec(m)-first):.8f}", f"{second:.8f}")
            z.append(y)
        print("Energy blocks [n,2n), no-occupation probability and limit")
        for n in (1, 2, 4, 8, 16, 32, 64):
            rate = D(0)
            for i in range(n, 2*n):
                x = r**i
                rate += D(c[i]//i)*sum(x**j/j for j in range(1, 2+30//i))
            print(n, f"{(-rate).exp():.15f}", f"{D(2)**(-a):.15f}")
        # The jumps for two scales at depth three span exactly two coordinates.
        def cols(l):
            x = -F(802193458133, 262144)*30*l
            y = -F(27311223015, 2*16777216)*l*l
            return (x-2*13*1728*y)/144, 30*y/144
        for j in range(1, 10):
            for k in range(-5, 6):
                aa, ab = cols(j)
                ba, bb = cols(k)
                assert bool(aa*bb-ab*ba) == (k != 0 and k != j)
        assert all(x-3*y+3*z == 0 for x, y, z in zip(cols(3), cols(2), cols(1)))
        print("Two-scale ranks and three-scale dependence OK")

if __name__ == "__main__":
    with redirect_stdout(StringIO()):
        w, c, h = data(192)
    probability_interval(c, h, w, 120)
    diagnostics(w, c, h)
    print("All fluctuation checks passed.")
