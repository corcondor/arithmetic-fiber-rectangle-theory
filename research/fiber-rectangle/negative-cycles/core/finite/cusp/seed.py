"""Finite descent base and independent check on the original integer.
Uses only the D + K f(D) resonant row, and an integer check at small p.
"""
from small import kernel, first_det, first_delta
from math import prod, isqrt


def original(p, n):
    # Entirely on positive powers.  Use B=(W d/dx)^3 W.
    w = [0, 1]
    for d in range(2, n+1):
        s = 0
        for i in range(1, d):
            for j in range(1, d+1-i):
                k = d+1-i-j
                s += w[i]*w[j]*w[k]*k*(1-2*(j+k-1))
        w.append(s % p)
    z = w
    for _ in range(3):
        z = [0]+[sum(w[j+1-i]*i*z[i] for i in range(1, j+1)) % p
                 for j in range(1, n+1)]
    # 2(D+1)KD^2 coefficient at d from i is 2(d+1)i^2 K[d-i].
    K = kernel(p, n)
    for j in range(1, n):
        z = [0]+[(4*((d-j)*z[d]+2*(d+1)*sum(
            K[d-i]*i*i*z[i] for i in range(1, d)))) % p
                 for d in range(1, n+1)]
    return z[n]


def run():
    good, bad = [], []
    for p in range(5, 402, 2):
        if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        K = kernel(p, p)
        k, delta = first_delta(p, 1, K)
        assert first_det(p, 1, K) == k
        (good if delta else bad).append(p)
        if p <= 43:
            for j in (1, 2):
                assert original(p, p*j+1) == pow(-16*delta, j, p)
    P = prod(good)
    assert P > 10**110
    assert bad == [7]
    print('primes 5..401 with first discrepancy nonzero at 1:', len(good))
    print('omitted primes in that interval:', bad)
    print('product:', P)
    print('check at p+1 and 2p+1 through 43 passed')


if __name__ == '__main__':
    run()
