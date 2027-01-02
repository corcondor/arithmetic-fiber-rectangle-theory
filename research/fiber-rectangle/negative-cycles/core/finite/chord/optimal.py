"""Optimal Tate lattice. Python 3.10+ with the standard library."""
from fractions import Fraction as Q
from math import comb, factorial as fac, lcm


def primes(n):
    return [k for k in range(2, n + 1) if all(k % j for j in range(2, k))]


def v(n, p):
    assert n
    t = 0
    while n % p == 0:
        n //= p
        t += 1
    return t


def bound(w, p, field):
    """0 = ordinary MZV, N >= 1 = path lattice over Q(mu_N)."""
    r = w // (p - 1)
    if field:
        if field % (4 if p == 2 else p) == 0:
            return v(field, p) * w + v(fac(w), p)
        if p == 2:
            return w + v(fac(w), p) + w // 2
    return r + v(fac(r), p)


def bernoulli(n):
    b = [Q(1)]
    for j in range(1, n + 1):
        b.append(-sum(comb(j + 1, k) * b[k] for k in range(j)) / (j + 1))
    return b


def witness(w, p, field, b):
    if field and field % (4 if p == 2 else p) == 0:
        return Q(1, p ** (v(field, p) * w) * fac(w))
    if p == 2:
        s, t = divmod(w, 2)
        return Q(-1, 48 if field else 24) ** s / (fac(s) * 2 ** t)
    k = p - 1
    r, m = divmod(w, k)
    c = (-b[k] / (2 * fac(k))) ** r / fac(r)
    return c if field else c * Q(-1, 24) ** (m // 2)


def bezout(inputs, D):
    """Return integer multipliers giving 1/D."""
    a = D
    out = [1]
    for x in inputs[1:]:
        assert D % x.denominator == 0
        k = x.numerator * (D // x.denominator)
        r, s, u, z = 1, 0, 0, 1
        while k:
            m = a // k
            a, k, r, u, s, z = k, a - m * k, u, r - m * u, z, s - m * z
        out = [r * c for c in out] + [s]
    assert abs(a) == 1
    return [c * a for c in out]


def main():
    wmax = 100
    b = bernoulli(wmax)
    fields = [0, 1, 2, 3, 4, 5, 7, 8, 9, 12, 18, 20, 25, 27, 28, 45, 72, 77, 105]
    print('w   MZV   Q   Q(i)')
    tests = cases = 0
    for w in range(1, wmax + 1):
        row = []
        for field in fields:
            if not field and w % 2:
                continue
            c = [Q(1)]
            D = 1
            for p in primes(max(w + 1, field)):
                e = bound(w, p, field)
                if not e:
                    continue
                a = witness(w, p, field, b)
                assert v(a.denominator, p) == e
                if field:
                    if field % (4 if p == 2 else p) == 0:
                        u = 1 + p ** v(field, p)
                    elif p == 2:
                        u = 3
                    else:
                        u = next(k for k in range(2, p * p) if k % p
                                 and len({pow(k, i, p) for i in range(p - 1)}) == p - 1
                                 and pow(k, p - 1, p * p) != 1)
                    assert sum(v(u ** j - 1, p) for j in range(1, w + 1)) == e
                c.append(a)
                D *= p ** e
                tests += 1
            assert lcm(*(z.denominator for z in c)) == D
            multipliers = bezout(c, D)
            assert sum(x * y for x, y in zip(c, multipliers)) == Q(1, D)
            cases += 1
            if field in (0, 1, 4):
                row.append(D)
        if not w % 2 and w <= 16:
            print(w, *row)
    print('maximum weight', wmax, 'lattices + Bezout', cases, 'prime witnesses', tests)
    print('MZV weight 4: 1/5760 = 1/1440 - 1/1920')
    assert Q(1, 5760) == Q(1, 1440) - Q(1, 1920)


if __name__ == "__main__":
    main()
