"""Exact finite probes, Jensen measures and normalization. Python >= 3.10."""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod
from itertools import combinations


@cache
def series(N, k, d):
    # State j is the count of marked ranks already placed.
    dp = {0: [Q(1)] + [Q(0)] * d}
    for t in range(1, N + 1):
        nd = {}
        for j, p in dp.items():
            for inc, n in ((1, k-j), (0, N-t+1-(k-j))):
                if n == 0:
                    continue
                a = nd.setdefault(j+inc, [Q(0)] * (d + 1))
                for l, x in enumerate(p):
                    a[l] += x * Q(n, N-t+1)
        if t != N:
            for j, p in nd.items():
                c = Q(j, t)-Q(k-j, N-t)
                for i in range(1, d + 1):
                    p[i] += c*p[i-1]
        dp = nd
    assert list(dp) == [k]
    return dp[k]


def transform(N, k, z):
    out = Q(0)
    for chosen in combinations(range(1, N+1), k):
        j = 0
        point = Q(1)
        for t in range(1, N):
            j += t in chosen
            c = Q(j, t)-Q(k-j, N-t)
            assert abs(z*c) < 1
            point /= 1-z*c
        out += point
    return out / comb(N, k)


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**j*v*det([row[:j]+row[j+1:] for row in A[1:]])
               for j, v in enumerate(A[0]))


def probe(N, k, h):
    d = max(12, h)
    a, b = series(N, 1, d), series(N, k, d)
    assert not any(b[1::2])
    assert b[0] == 1
    B, D = [], []
    for j in range(2, d+1, 2):
        w = factorial(j-2)
        B.append(w*b[j])
        D.append(w*(k**j*a[j]-b[j]))
    for mu in [B, D]:
        for shift in range(2):
            for n in range(1, 4):
                assert det([[mu[i+j+shift] for i in range(n)] for j in range(n)]) > 0
    # The alternating Hamming sum has no t^j with j<h.
    for j in range(h+1):
        c = sum((-1)**l*comb(h, l)*(h-2*l)**j for l in range(h+1))
        assert c == (2**h*factorial(h) if j == h else 0)
    # Enumerate all subsets for one nonzero rational t.
    t = Q(1, 2*h*k)
    def H(k, t):
        return sum((-1)**l*comb(h,l)*transform(N,k,t*(h-2*l))
                   for l in range(h+1))/2**h
    assert H(1, k*t) > H(k, t) > 0
    print("N,k,h", N,k,h, "B_h", b[h]*factorial(h),
          "D_h", (k**h*a[h]-b[h])*factorial(h))


def coefficient_rule(m):
    # [k] binom(k,m+1) by multiplying out its factors.
    v = [Q(1)]
    for j in range(m+1):
        v = [Q(x-j*y, j+1) for x,y in zip([0]+v,v+[0])]
    assert v[1] == Q((-1)**m,m+1)
    for d in range(1,m+2):
        assert sum(Q((-1)**(b-1)*comb(m+1,b)*b**d,b)
                   for b in range(1,m+2)) == int(d==1)
    assert all(sum(v[j]*k**j for j in range(m+2)) == comb(k,m+1)
               for k in range(2*m+5))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for m in range(2, 40):
        coefficient_rule(m)
    print("binomial normalizations checked")
    for N,k,h in [(7,3,10), (9,4,14), (11,5,18)]:
        probe(N,k,h)
    # Original depth two, [z] of the first Ihara bracket on the grid.
    L2 = 2*(4*2**2-2*2**4+3-5)
    assert L2 == -36
    print("paired B_10 / 10!",(-1)**3*2*factorial(2)*8*L2)
