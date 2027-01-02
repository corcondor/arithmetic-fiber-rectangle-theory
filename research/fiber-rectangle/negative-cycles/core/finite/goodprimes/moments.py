"""Exact checks for moments.md (binomial moments of |U_p| only).

Python 3.10+, standard library only, assertions enabled.
Usage:  python -B moments.py [tables ...]
Without arguments the four tables ../sixth/spectrum.txt, ../seventh/primes.txt,
../eighth/primes.txt and primes.txt (5 <= p <= 15,000) are read.  The
construction of section 3 uses floating point only to place the spikes and
zeros; its printed values are rounded to two decimals.
"""
from fractions import Fraction as Q
from math import comb, isqrt, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
DEFAULT = [HERE.parent/'sixth/spectrum.txt', HERE.parent/'seventh/primes.txt',
           HERE.parent/'eighth/primes.txt', HERE/'primes.txt']

if not __debug__:
    raise SystemExit('Do not disable assertions.')


def C(x, j):
    return comb(x, j) if x >= j else 0


# ---------------------------------------------------------------- 1. polynomial inequalities
def lower3(x):          # (1-x)(3-x)^2/9 in the binomial basis
    return 1 - Q(C(x, 1)) + Q(8, 9)*C(x, 2) - Q(2, 3)*C(x, 3)


def upper2(x):          # 1 - x + C(x,2) = (x-1)(x-2)/2
    return 1 - C(x, 1) + C(x, 2)


def lower_t(x, t):      # (1-x)(1-tx)^2 = 1 - C1 + (4t-4t^2) C2 - 6t^2 C3
    return 1 - C(x, 1) + (4*t - 4*t*t)*C(x, 2) - 6*t*t*C(x, 3)


def check_polynomials():
    for x in range(0, 4001):
        ind = 1 if x == 0 else 0
        assert lower3(x) == Q((1 - x)*(3 - x)**2, 9)
        assert lower3(x) <= ind <= upper2(x)
        assert upper2(x) == Q((x - 1)*(x - 2), 2)
        for t in (Q(0), Q(1, 7), Q(1, 3), Q(1, 2), Q(1)):
            assert lower_t(x, t) == (1 - x)*(1 - t*x)**2 <= ind
    # equality cases used for sharpness
    assert [lower3(x) for x in (0, 1, 3)] == [1, 0, 0]
    assert [upper2(x) for x in (0, 1, 2)] == [1, 0, 0]
    print('polynomial inequalities: ok on 0..4000 (all x follows from the factored forms)')


# ---------------------------------------------------------------- 2. extremal distributions
def moments_of(dist):
    tot = sum(dist.values())
    assert tot == 1
    return [sum(w*C(x, j) for x, w in dist.items()) for j in (1, 2, 3)]


def check_extremes():
    low = {0: Q(1, 3), 1: Q(1, 2), 3: Q(1, 6)}
    assert moments_of(low) == [1, Q(1, 2), Q(1, 6)]
    assert low[0] == Q(1, 3)
    print('lower extreme {0,1,3} with weights (1/3,1/2,1/6): P(0)=1/3, moments (1,1/2,1/6)')
    for N in (4, 10, 100, 10**6):
        wN = Q(1, N*(N - 1)*(N - 2))
        w2 = Q(1, 2) - Q(comb(N, 2), 1)*wN
        w1 = 1 - 2*w2 - N*wN
        w0 = 1 - w1 - w2 - wN
        assert min(w0, w1, w2, wN) >= 0
        d = {0: w0, 1: w1, 2: w2, N: wN}
        assert moments_of(d) == [1, Q(1, 2), Q(1, 6)]
        assert w0 == Q(N - 1, 2*N)
        print(f'upper family N={N}: P(0)=(N-1)/(2N)={float(w0):.9f}')
    # two moments alone force nothing: {0,1,N}
    for N in (3, 10, 1000):
        wN = Q(1, N*(N - 1))
        w1 = 1 - N*wN
        w0 = 1 - w1 - wN
        assert moments_of({0: w0, 1: w1, N: wN})[:2] == [1, Q(1, 2)] and w0 == Q(1, N)
    print('two moments alone: {0,1,N} gives P(0)=1/N -> 0')
    # the optimal t in (1-x)(1-tx)^2 for the bound 1/(2+6 M3)
    for M3 in (Q(0), Q(1, 6), Q(1, 2), Q(3)):
        t = 1/(2 + 6*M3)
        val = 1 - 1 + (4*t - 4*t*t)*Q(1, 2) - 6*t*t*M3
        assert val == 1/(2 + 6*M3)
    print('two moments and an upper bound M3: density >= 1/(2+6 limsup M3)')


# ---------------------------------------------------------------- 3. the construction for sharpness
def construction(Cc, m):
    """Values 0, 1 and spikes floor(2 sqrt(C) i^(1/3)); returns (max_i i^(1/3) d_i over the last half, G_m / m^(2/3))."""
    D = 0.0      # sum(C(x,2) - 1/2)
    B = 0        # sum(x - 1)
    G = 0
    worst = 0.0
    root = sqrt(Cc)
    for i in range(1, m + 1):
        s = i**(1/3)
        x = 1
        if D - 0.5 < -Cc*s*s:
            x = max(2, int(2*root*s))
        elif B > Cc*s*s - 2*root*s - 1:      # keep room for the next spike
            x = 0
        D += x*(x - 1)/2 - 0.5
        B += x - 1
        G += (x == 0)
        if i > m//2:
            worst = max(worst, s*max(abs(D), abs(B))/i)
    return worst, G/m**(2/3)


def check_construction():
    for Cc in (0.25, 0.5, 0.75, 1.0):
        worst, g = construction(Cc, 2*10**6)
        target = max(0.0, 3/(4*Cc**0.5) - Cc)
        print(f'construction C={Cc}: max i^(1/3) d_i on [m/2,m] = {worst:.2f}, G_m/m^(2/3) = {g:.2f}, predicted limit {target:.2f}')
        assert worst <= Cc*1.005
        assert abs(g - target) < 0.05


# ---------------------------------------------------------------- 4. data
def read(paths):
    data = {}
    for path in paths:
        for line in Path(path).read_text().splitlines():
            if not line.strip():
                continue
            a, b = line.split('|')
            p, g, d, h, *u = map(int, a.split())
            w = list(map(int, b.split()))
            assert p not in data and d == p - (p + 1)//3
            data[p] = (u, w)
    return dict(sorted(data.items()))


def cube_root_floor(v, digits=6):
    a = v.numerator*10**(3*digits)//v.denominator
    lo, hi = 0, 1
    while hi**3 <= a:
        hi *= 2
    while hi > lo + 1:
        mid = (lo + hi)//2
        if mid**3 <= a:
            lo = mid
        else:
            hi = mid
    z, t = divmod(lo, 10**digits)
    return f'{z}.{t:0{digits}d}'


def check_data(paths):
    data = read(paths)
    ps = list(data)
    top = ps[-1]
    assert ps == [q for q in range(5, top + 1) if q > 1 and all(q % i for i in range(2, isqrt(q) + 1))]
    for name, pick, targets in (('U', 0, [Q(1, 1), Q(1, 2), Q(1, 6)]), ('W', 1, [Q(1, 1), Q(1, 2), Q(1, 6)])):
        xs = [len(data[p][pick]) for p in ps]
        m = len(xs)
        S = [sum(C(x, j) for x in xs) for j in (1, 2, 3)]
        M = [Q(s, m) for s in S]
        zero = xs.count(0)
        d2 = max(abs(M[0] - 1), abs(M[1] - Q(1, 2)))
        val = 1 - M[0] + Q(8, 9)*M[1] - Q(2, 3)*M[2]
        up = 1 - M[0] + M[1]
        # termwise: 1_{x=0} >= x(x-1)/K + 1 - x whenever K >= max(x,1); here K_i is the running maximum
        run, lhs = 1, Q(0)
        for x in xs:
            run = max(run, x)
            lhs += Q(x*(x - 1), run) + 1 - x
        assert zero >= lhs
        # the same pointwise inequalities give the finite-average versions exactly
        assert val <= Q(zero, m) <= up
        print(f'{name}: m={m} up to {top}, empty {zero} ({float(Q(zero, m)):.6f}), '
              f'M1={S[0]}/{m}={float(M[0]):.6f}, M2={float(M[1]):.6f}, M3={float(M[2]):.6f}, '
              f'm^(1/3) d_m={float(Q(m)**Q(1,3))*float(d2):.6f} (cube: {cube_root_floor(m*d2**3)})')
        print(f'   finite values of the two bounds: lower3={float(val):.6f}, upper2={float(up):.6f}, '
              f'partial summation certificate {float(lhs):.2f} <= {zero}')
    U = [len(data[p][0]) for p in ps]
    W = [len(data[p][1]) for p in ps]
    m = len(U)
    mu, mw = sum(U)/m, sum(W)/m
    cov = sum((a - mu)*(b - mw) for a, b in zip(U, W))/m
    vu = sum((a - mu)**2 for a in U)/m
    vw = sum((b - mw)**2 for b in W)/m
    print(f'correlation of |U_p| and |W_p|: {cov/(vu*vw)**0.5:.4f}')


if __name__ == '__main__':
    check_polynomials()
    check_extremes()
    check_construction()
    check_data(sys.argv[1:] or DEFAULT)
