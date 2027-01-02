"""Finite certificates for all unit deformations at p=11 and 41. Python 3.10+."""
from collections import Counter
from functools import cache
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'thirteenth'))
from reductions import seed


def f(n):
    return 2*n*n*(n+1)


@cache
def original(p, n, M):
    return seed(p, n, M)


@cache
def data(p, t, M, n):
    beta, K = original(p, n, M)
    powers = [1] + [pow(t, i, M) for i in range(n)]
    return [[a*b % M for a, b in zip(row, powers)] for row in (beta, K)]


def first(p, t, r):
    # C_r and c_p modulo p^2. The path identity c_p = delta_1 holds mod p.
    M = p*p
    beta, K = data(p, t, M, 3*p)
    z = [1]
    for j in range(1, p+1):
        c = sum(K[i]*z[j-i] for i in range(1, j+1)) % M
        if j < p:
            z.append(c*f(r-j)*pow(j, -1, M) % M)
    return sum(beta[r-j]*z[j] for j in range(r)) % M, c


def discrepancies(p, t, r):
    # Ordinary triangular U, evaluated independently of the path calculation.
    _, K = data(p, t, p, 3*p)
    u, v, w, g = [0], [0], [0], [1]
    for j in range(1, 3*p+1):
        u.append(sum(K[i]*g[j-i] for i in range(1, j+1)) % p)
        v.append((j*u[j]+f(r)*sum(u[i]*u[j-i] for i in range(1, j))) % p)
        w.append((j*v[j]+f(r)*sum(u[i]*v[j-i] for i in range(1, j))) % p)
        g.append(-2*((3*r*r+2*r)*u[j]-(3*r+1)*v[j]+w[j]) % p)
    return [(u[p*i]-u[i]) % p for i in (1, 2, 3)]


def vf(p, n):
    return n//p + vf(p, n//p) if n >= p else 0


def value(p, t, r, k, d, e, T, digits=1):
    # k=1 gives F/p mod p at a seed zero. Otherwise compute F_e using
    # sigma_0, valid mod p or, at a zero mod p, through modulus p^2.
    m = r+p*(e+k*T)
    V = [vf(p, i) for i in range(m)]
    loss = V[-1]-T-vf(p, T)
    M = p**(digits+loss+(k == 1))
    beta, K = data(p, t, M, max(m, 3*p))
    z = [1]
    for j in range(1, m):
        v = sum(p**(V[j-1]-V[i])*z[i]*K[j-i] for i in range(j))
        unit = j//p**(V[j]-V[j-1])
        z.append(v*f(m-j)*pow(unit, -1, M) % M)
    y = sum(p**(V[-1]-V[i])*z[i]*beta[m-i] for i in range(m)) % M
    if k == 1:
        assert not e and digits == 1 and not loss and y % p == 0
        return y//p*pow(z[p*T], -1, p) % p
    assert y % p**loss == 0
    assert digits == 1 or (digits == 2 and y % p**(loss+1) == 0)
    sigma = f(r)*d*pow(k, -1, p) % p
    return y//p**loss*(factorial(T)//p**vf(p, T))*pow(sigma, -T, p**digits) % p**digits


def interpolate(V, p):
    # Newton expansion in falling factorials, converted to monomials.
    C, basis = [0]*len(V), [1]
    for i in range(len(V)):
        z = V[0]*pow(factorial(i), -1, p) % p
        for j, v in enumerate(basis):
            C[j] = (C[j]+v*z) % p
        basis = [((basis[j-1] if j else 0) - i*(basis[j] if j < len(basis) else 0)) % p
                 for j in range(len(basis)+1)]
        V = [(b-a) % p for a, b in zip(V, V[1:])]
    return C


def run(p):
    counts = Counter()
    cap = [0]*p
    print('p =', p)
    print('t0 r k C0 delta_k A B C')
    for t in range(1, p):
        for r in range(1, p-1):
            a, c = first(p, t, r)
            if a % p and c % p:
                counts[0] += 1
                continue
            ds = discrepancies(p, t, r)
            assert ds[0] == c % p and any(ds)
            k, d = next((i, v) for i, v in enumerate(ds, 1) if v)
            counts[k] += 1
            a1, c1 = first(p, t+p, r)
            assert (a1-a) % p == (c1-c) % p == 0
            da, dc = (a1-a)//p % p, (c1-c)//p % p
            C0 = a % p
            assert bool(C0) == (k > 1)

            def sample(T, Z, e=int(k > 1)):
                return value(p, t+p*Z, r, k, d, e, T)

            A = sample(0, 0)
            B = (sample(1, 0)-A) % p
            C = (sample(0, 1)-A) % p
            if k == 1:
                assert C == da and B
            else:
                assert C == C0*f(r)*dc % p
                assert sample(0, 0, 0) == C0
            print(t, r, k, C0, d, A, B, C)
            if B:
                cap[t] += 1
            elif (p, t, r) == (11, 5, 8):
                assert (k, d, A, C) == (2, 9, 0, 10)
                cap[t] += 2
            else:
                assert (p, t, r, k, A, C) == (41, 10, 33, 2, 21, 0)
            if k == 3:
                # Quadratic coefficients in the order 1, T, Z, T^2, TZ, Z^2.
                assert B
                x, y, u = interpolate([sample(i, 0, 2) for i in range(3)], p)
                x0, z, w = interpolate([sample(0, i, 2) for i in range(3)], p)
                assert x == x0
                v = (sample(1, 1, 2)-x-y-z-u-w) % p
                assert [(2*C0*j) % p for j in (u, v, w)] == [B*B % p, 2*B*C % p, C*C % p]
                print('  e=2', x, y, z, u, v, w)
                D = [(y*y-4*u*x) % p, (2*y*v-4*u*z) % p, (v*v-4*u*w) % p]
                assert D[2] == 0 and (D[1] or D[0] == 16)
                print('  discriminant', *D)
                cap[t] += 2
    print('ordinary, k=1, k=2, k=3:', [counts[i] for i in range(4)])
    print('bounds by t0 from 1 to p-1:', *cap[1:])
    print('zero bound at t0:', *(t for t in range(1, p) if cap[t] == 0))
    assert max(cap) == {11: 5, 41: 6}[p]
    print()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(11)
    run(41)
    for Y in (0, 1):
        V = [value(11, 5+121*Y, 8, 2, 9, 1, T, 2)//11 for T in range(7)]
        P = interpolate(V, 11)
        assert P == [(9-Y) % 11, 0, 9, 0, 0, 0, 0]
        print('11-adic singular row, Y =', Y, 'values', V, 'coefficients', P)
