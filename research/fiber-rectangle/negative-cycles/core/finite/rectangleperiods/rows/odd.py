"""Exact checks of odd.md by the integral recurrence for L / 4**(m-1)."""
from math import comb, factorial

if not __debug__:
    raise RuntimeError("enable assertions")


def v(x, p):
    assert x > 0
    j = 0
    while x % p == 0:
        x //= p
        j += 1
    return j


def c(A, B, m, p):
    f = factorial(m-1)
    u = p**v(f, p)
    mod = p*u
    C, E = A+1, B-A-1
    g = [0, 1]
    powers = [pow(i, 2*A, mod) for i in range(m+1)]
    for n in range(2, m+1):
        g.append(sum(comb(n-2, i-1)*powers[i]*(n-i-C*i)*g[i]*g[n-i]
                     for i in range(1, n)) % mod)
    h = [pow(i, 2*B, mod)*g[i] % mod for i in range(1, m+1)]
    for r in range(1, m):
        out = h[1:]
        for n in range(len(out)):
            z = r+n+1
            for j in range(n+1):
                i, l = r+j, n-j+1
                K = (C*i+E*l)*powers[z]-(i+E*l)*powers[l]
                out[n] += comb(n, j)*K*h[j]*g[l]
            out[n] %= mod
        h = out
    assert h[0] % u == 0
    return h[0]//u * pow(f//u, -1, p) % p


def check(p, k, t, m):
    n = m-1
    A = k*(p-1)//2
    B = 1+t*(p-1)//2
    assert p**v((A+1)*n+B, p) >= m and m % p
    actual = c(A, B, m, p)
    predicted = pow(-A, n, p)*comb((p*k+1)*n+p*t+2, n) % p
    assert actual == predicted, (p, k, t, m, actual, predicted)
    return actual


total = units = 0
for p in (3, 5, 7, 11, 13, 17):
    for k in range(1, 11):
        for t in range(13):
            for m in range(2, 30):
                A = k*(p-1)//2
                B = 1+t*(p-1)//2
                if A == B or m % p == 0 or p**v((A+1)*(m-1)+B, p) < m:
                    continue
                total += 1
                units += bool(check(p, k, t, m))
print("Cases under the row condition:", total, "units:", units)
for s in (1, 2):
    m = 1 + (49**s-1)//16
    vals = [check(7, 5+16*t, t, m) for t in range(7)]
    assert vals == [pow(-3*(1-t)**3, s, 7) for t in range(7)]
    print("m =", m, "c mod 7 for t=0,...,6:", vals)
