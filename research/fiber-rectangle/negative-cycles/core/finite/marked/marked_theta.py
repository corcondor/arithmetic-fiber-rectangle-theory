"""Theta series from the two integral lattices with and without the mark."""
from math import isqrt


def theta(A, B, C, N):
    D = 4*A*C-B*B
    v = [0]*(N+1)
    for y in range(-isqrt(4*A*N//D), isqrt(4*A*N//D)+1):
        R = isqrt(4*A*N-D*y*y)
        for x in range(-((R+B*y)//(2*A)), (R-B*y)//(2*A)+1):
            v[A*x*x+B*x*y+C*y*y] += 1
    return v


def primes(n):
    sieve = bytearray([1])*(n+1)
    for i in range(2, n+1):
        if sieve[i]:
            yield i
            sieve[i*i:n+1:i] = bytes(n//i-i+1) if i*i <= n else b''


def halfdiff(a, b):
    assert all((x-y) % 2 == 0 for x, y in zip(a, b))
    return [(x-y)//2 for x, y in zip(a, b)]


def T(a, p):
    # Only p=3,7,11, split and prime to 656.
    assert p in (3, 7, 11)
    return [a[p*i]+(a[i//p] if i % p == 0 else 0)
            for i in range((len(a)-1)//p+1)]


def main():
    N = 242000
    d1 = halfdiff(theta(11, -20, 24, N), theta(7, 4, 24, N))
    d3 = halfdiff(theta(3, 4, 56, N), theta(15, -52, 56, N))
    plain = halfdiff(theta(7, 2, 6, N), theta(3, 2, 14, N))
    for a, b, m, h in ((d1, d3, 1, -1), (d3, d1, 3, -1)):
        assert not any(a[::2])
        t3 = T(T(a, 3), 3)
        t4 = T(T(t3, 3), 3)
        for i, v in enumerate(t3):
            assert v == m*a[i]+h*b[i]
        for i, v in enumerate(t4):
            assert v == 4*t3[i]-2*a[i]
        s, t = T(a, 7), T(a, 11)
        assert all(x == -y for x, y in zip(s, t))
        for i, v in enumerate(T(t, 11)):
            assert v+t3[i] == 4*a[i]
    print("T_3^2, T_3^4, T_7+T_11, T_3^2+T_11^2 through:",
          N//9, N//81, N//11, N//121)
    print("D1", [(i, d1[i]) for i in range(1, 100) if d1[i]])
    print("D3", [(i, d3[i]) for i in range(1, 100) if d3[i]])
    vals = {(1, 0): 32, (-1, 0): 28, (0, 1): 0, (0, -1): 3}
    sets = {j: [] for j in vals.values()}
    cnt = 0
    for ell in primes(N):
        cnt += 1
        pair = d1[ell], d3[ell]
        if ell % 4 == 3 and pow(ell, 20, 41) == 40:
            j = vals[pair]
            sets[j].append(ell)
            assert plain[ell] == (1 if j in (28, 32) else -1)
        else:
            assert pair == (0, 0)
    print("prime check through", N, "total primes", cnt)
    for j, seq in sets.items():
        print("j", j, "count", len(seq), "first 10", *seq[:10])


if __name__ == "__main__":
    main()
