"""Exact reduced forms, Hecke theta counts and character checks. No packages."""
from math import gcd, isqrt
from collections import Counter

D = -167 * 193
N = 100000


def reduced_forms(d):
    assert d < 0 and d % 4 in (0, 1)
    for a in range(1, isqrt(-d // 3) + 1):
        for b in range(1 - a, a + 1):
            c, rem = divmod(b * b - d, 4 * a)
            if not rem and c >= a and (c > a or b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


def reduce_form(a, b, c):
    while True:
        assert a > 0 and b*b - 4*a*c == D
        t = (b+a-1) % (2*a) + 1-a
        c += (t*t-b*b) // (4*a)
        b = t
        if a <= c:
            return a, abs(b) if c == a else b, c
        a, b, c = c, -b, a


def powers():
    # The root of T^2-T+8058 used here is 18 modulo 41.
    p, u, r = 41, 41, 18
    C = (1-D)//4
    for k in range(1, 243):
        c, rem = divmod(r*r-r+C, u)
        assert not rem and 0 <= r < u
        yield k, reduce_form(u, 2*r-1, c)
        r += (-c * pow(2*r-1, -1, p) % p) * u
        u *= p


def chi(n):
    a, b = pow(n, 83, 167), pow(n, 96, 193)
    return (-1 if a == 166 else a) * (-1 if b == 192 else b)


def primes(n):
    test = bytearray([1]) * (n+1)
    for p in range(2, n+1):
        if test[p]:
            yield p
            for j in range(p*p, n+1, p):
                test[j] = 0


def check():
    forms = set(reduced_forms(D))
    row = dict(powers())
    assert len(forms) == 242 and set(row.values()) == forms
    assert row[242] == (1, 1, 8058)
    assert row[1] == (41, 35, 204)
    print('D', D, 'h(D)', len(forms), 'distinct successive classes', len(set(row.values())))
    for k in [1, 2, 11, 22, 121, 242]:
        print(k, *row[k])
    for d in (-4, -164, -167, -4*41**2):
        print('D', d, 'h(D)', len(list(reduced_forms(d))))
    ps = list(primes(N))
    assert 167 in ps and 193 in ps
    prime_reps = {p: [] for p in ps}
    # Q(x,y)=n, retaining one element of each pair +/- (x,y).
    counts = [0]*(N+1)
    linear = [0]*(N+1)
    quadratic = [0]*(N+1)
    for k, (a, b, c) in row.items():
        for y in range(isqrt(4*a*N // (-D)) + 1):
            z = isqrt(4*a*N + D*y*y)
            lo = -((z+b*y)//(2*a)) if y else 1
            hi = (z-b*y)//(2*a)
            for x in range(lo, hi+1):
                n = a*x*x + b*x*y + c*y*y
                assert 1 <= n <= N
                counts[n] += 1
                linear[n] += k
                quadratic[n] += k*k
                if n in prime_reps:
                    prime_reps[n].append(k%242)
    target = [0]*(N+1)
    for d in range(1, N+1):
        sign = chi(d)
        for n in range(d, N+1, d):
            target[n] += sign
    assert counts == target and all(x%121 == 0 for x in linear)
    print('checked norms 1 through', N, 'against divisor sums and linear cancellation')
    assert prime_reps[41] == [1, 241] and quadratic[41]*6 % 11 == 1
    distr = Counter()
    for p, L in prime_reps.items():
        sign = chi(p)
        if p == 2:
            assert sign == 1
        else:
            assert pow(D, (p-1)//2, p) == sign % p
        assert len(L) == 1 + sign
        if sign == 1:
            assert sum(L)%242 == 0 and quadratic[p]*6%11 == L[0]**2%11
            tag = {1:'order 121', 11:'order 11', 121:'trivial value'}[gcd(L[0],121)]
        elif sign == -1:
            tag = 'inert'
        else:
            assert L[0]%121 == 0
            tag = 'ramified'
        distr[tag] += 1
        if p in (2, 5, 7, 11, 13, 41, 167, 193, 9043):
            print('p', p, 'chi', sign, 'classes', sorted(L), 'B_p', quadratic[p]*6%11)
    print('primes', len(ps), sorted(distr.items()))
    print('inert primes above 32000 through', N, sum(chi(p) == -1 for p in ps if p > 32000))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O')
    check()
