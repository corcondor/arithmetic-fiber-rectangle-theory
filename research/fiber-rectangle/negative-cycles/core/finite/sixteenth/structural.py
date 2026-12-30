"""Structural stability and a rational growth certificate. Python 3.10+, NumPy."""
from fractions import Fraction
from importlib.util import spec_from_file_location, module_from_spec
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / 'twelfth'))
# plus uses the earlier file seventh/eleven.py via its original search path.
import numpy as np
from plus import all11, coefficients, diag, eleven, matrices, norm, pair
from plus import polynomial, reduce, states

spec = spec_from_file_location('unit_disc', here / 'eleven16.py')
disc = module_from_spec(spec)
spec.loader.exec_module(disc)


def ratio(t, b, q):
    """F(q) mod 11^3 for h=1 on the side 11 | m+1."""
    p = 11
    P = p*p
    m = b*p-1+q*P
    V = [disc.vf(p, j) for j in range(m)]
    denominator_cost = V[q*P]-q-disc.vf(p, q)
    numerator_cost = V[-1]-q-disc.vf(p, q)
    M = p**(3+numerator_cost)
    beta, K = disc.data(p, t, M, m)
    z = [1]
    for j in range(1, m):
        v = sum(p**(V[j-1]-V[i])*z[i]*K[j-i] for i in range(j))
        unit = j//p**(V[j]-V[j-1])
        z.append(v*disc.f(m-j)*pow(unit, -1, M) % M)
    y = sum(p**(V[-1]-V[i])*z[i]*beta[m-i] for i in range(m)) % M
    assert z[q*P] % p**denominator_cost == y % p**numerator_cost == 0
    return (y//p**numerator_cost)*pow(z[q*P]//p**denominator_cost, -1, p**3) % p**3


def examples():
    for p, r in [(5, 1), (7, 2)]:
        checks = [tuple(a % p for a in disc.first(p, t, r)) for t in range(1, p)]
        if p == 7:
            # At t=6 use r=1, as the seed in r=2 vanishes there.
            checks[-1] = tuple(a % p for a in disc.first(7, 6, 1))
        assert all(a and c for a, c in checks)
        print('auxiliary', p, '(seed, discrepancy):', checks)
    checks = [disc.first(p, 1, 1)[1] % p for p in (17, 19)]
    assert all(checks)
    print('at t=1, r=1, first discrepancies at 17 and 19:', checks)
    for t in (1, 12, 34, 155, 46190):
        for b in (2, 8):
            u, v, w = (ratio(t, b, q) for q in range(3))
            quadratic = (u-2*v+w)*pow(2, -1, 1331) % 1331
            linear = (v-u-quadratic) % 1331
            assert u % 11 == linear % 11 == quadratic % 121 == 0
            if b == 2:
                assert linear % 121 == 0 and quadratic == 9*121
            else:
                assert linear//11 % 11 == 2
            print('t', t, 'b', b, 'mod 1331 coefficients:', u, linear, quadratic)


def growth():
    T, X, L = reduce(*matrices(eleven.load()['P']))
    Q = states(T, X)
    n = len(Q)
    assert n == 2846
    labels = {tuple(v): i for i, v in enumerate(Q)}
    labels[(0,)*len(X)] = n
    rows = [[labels[norm(x)] for x in T @ v] for v in Q]
    assert all(len(row) == 11 for row in rows)
    weights = [1]*n+[0]
    for _ in range(32):
        weights = [sum(weights[i] for i in row) for row in rows]+[0]
    assert min(weights[:-1]) > 0
    ratios = [Fraction(sum(weights[i] for i in row), a)
              for row, a in zip(rows, weights[:-1])]
    lower = Fraction(1082115296979634, 10**14)
    upper = Fraction(1082115296979635, 10**14)
    assert lower < min(ratios) <= max(ratios) < upper
    print('certified lower and upper:', lower, upper)
    print('minimum ratio:', min(ratios))
    print('maximum ratio:', max(ratios))
    return T, X, L, Q, labels


# Series modulo (11, Z^6). Only the first six coefficients are required.
D = 6
p = 11
N = D*p


def prod(x, y):
    return np.convolve(x, y)[:D] % p


def inverse(x):
    a = pow(int(x[0]), -1, p)
    y = np.zeros(D, dtype='int32')
    y[0] = a
    for i in range(1, D):
        y[i] = -a*(x[1:i+1] @ y[i-1::-1]) % p
    return y


def transfer(H, w):
    # A[l-1] is the l-th block, V carries the selected corrections.
    V = np.zeros((N, D), dtype='int32')
    A = np.zeros((D, D), dtype='int32')
    V[0, 0] = 1
    for j in range(1, N+1):
        v = H[1:j+1][::-1] @ V[:j]*w % p
        if j % p == 0:
            A[j//p-1] = v
        else:
            div = pow(j, -1, p)
            for i in range(D):
                V[j, i] = (v[i]-(V[j, i-1] if i else 0))*div % p
    assert A[0, 0] == w*(H[p]-H[1]) % p != 0
    # X = Z/R. Each iteration gains one correct coefficient.
    X = np.zeros(D, dtype='int32')
    for _ in range(D):
        s = A[-1]
        for j in reversed(range(D-1)):
            s = (A[j]+prod(s, X)) % p
        X[1:] = inverse(s)[:-1]
    # U[N+c-i] = sum_l X^l V[c+lp-i], with V[j]=0 for j<0.
    U = np.zeros((N+p, D), dtype='int32')
    U[-p:] = V[:p]
    Xl = X
    for l in range(1, D):
        VX = np.array([prod(z, Xl) for z in V[:(l+1)*p]])
        U[-(l+1)*p:] += VX
        Xl = prod(Xl, X)
    return np.hstack([U[N+c::-1][:N] for c in range(p)]) % p


def jets(T, X, L, Q, labels):
    Hden, A, E = pair(polynomial(all11.TABLES[0]))
    C = Q @ coefficients(T, L, N-1).T % p
    samples = []
    # At h=1 the start has no initial zero digit.
    assert all(labels[norm(W @ X)] < len(Q) for W in T[1:])
    for h in range(1, 5):
        A = (A*E).cartier()
        H = np.array(diag(A, Hden, N+1), dtype='int32')
        counts = np.zeros(D, dtype='int64')
        small = []
        for b0 in range(1, 6):
            w = 2*b0*b0 % p
            values = (C @ transfer(H, w) % p).reshape(-1, p, D)
            assert np.all(np.any(values != 0, axis=2))
            orders = np.argmax(values != 0, axis=2)
            counts += np.bincount(orders.ravel(), minlength=D)
            if h > 2:
                continue
            for b in range(1, p**h):
                if b % p not in (b0, p-b0):
                    continue
                x = X
                for _ in range(h-1):
                    x = T[0] @ x % p
                j = b
                for _ in range(h):
                    x = T[j % p] @ x % p
                    j //= p
                pos = labels[norm(x)]
                assert pos < len(Q)
                small.extend(orders[pos])
                if h == 1:
                    scale = int(next(v for v in x if v))
                    for c, deg in enumerate(orders[pos]):
                        if deg:
                            samples.append((b*p+c*p*p, int(deg), int(values[pos,c,deg])*scale % p))
        assert sum(counts) == 2846*5*p
        print('h mod 5 =', h, 'orders 0 to 5:', *counts)
        if h <= 2:
            print('  actual orders at h =', h, ':', *np.bincount(small, minlength=D),
                  'bound', sum(small))
            assert len(small) == 10*p**h and sum(small) == (10 if h == 1 else 137)
        A = (A*E).cartier()
    return sorted(samples)


def direct(r, q, t=1):
    # h=1, 11 | m. Store p^floor(j/P) z_j. Up to 2P the remaining
    # divisions are by p-adic units after cancellation against f(m-j).
    P = p**3
    m = r+q*P
    assert m <= 2*P+22
    M = p**3
    B, K = disc.data(p, t, M, 2*P+22 if t == 1 else m)
    z = [1]
    for j in range(1, m):
        v = sum(p**((j-1)//P-i//P)*z[i]*K[j-i] for i in range(j))
        u = j
        a = disc.f(m-j)*(p if j % P == 0 else 1)
        while u % p == 0:
            assert a % p == 0
            a //= p
            u //= p
        z.append(v*a*pow(u, -1, M) % M)
    y = sum(p**(q-i//P)*z[i]*B[m-i] for i in range(m)) % M
    return y*pow(z[q*P], -1, M) % M


def check(samples):
    print('h=1, t=1. r, degree, scaled leading coefficient, F(0)/11 mod 11, root mod 11')
    for r, deg, lead in samples:
        a = direct(r, 0)
        b = direct(r, 1)
        assert a % p == b % p == 0
        if deg == 1:
            assert (b-a)//p % p == lead
            root = -a//p*pow(lead, -1, p) % p
        else:
            assert deg == 2 and r == 22 and (b-a) % p**2 == 0
            assert (direct(r, 2)-2*b+a)*pow(2, -1, p**3) % p**3 == lead*p**2
            assert a//p % p == 7 and direct(r, 0, 12)//p % p == 4
            root = 'none'
        print(r, deg, lead, a//p % p, root)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    examples()
    check(jets(*growth()))
