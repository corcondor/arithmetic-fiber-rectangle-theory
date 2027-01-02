"""Optional independent scalar check against the equal-mark tower."""
from math import comb, factorial
from weighted3 import tower

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def newton(vals, n):
    a = list(vals)
    out = 0
    for k in range(len(vals)):
        out += a[0]*comb(n,k)
        a = [b-c for b,c in zip(a[1:],a)]
    return out


def val(a):
    assert a
    n = 0
    while a % 3 == 0:
        a //= 3
        n += 1
    return n


def rule(m):
    if m%3 == 1:
        n = m//3
        # delta modulo 729 from tern1.txt
        d = newton([564,474,348,105,150,645,51], n) % 729
        assert n < 729
        return 1, comb(d,n)
    r, j = divmod(m,9)
    assert r < 27
    if j in (0,6):
        n = m//3
        # alpha modulo 81 from tern02.txt
        a = newton([0,60,57,72,24,75,63,69,12], n) % 81
        assert a%3 == 0
        return 9, comb((a//3-1)%27, r-int(j==0))
    if j == 2:
        n = (m+1)//3
        a = newton([1,31,25,64,67,34,46,22,43], n) % 81
        assert a%3 == 1
        return 9, -comb((a-1)//3, r)
    return 9, 0


for m, (a, _) in enumerate(tower(242,1,0),1):
    k, b = rule(m)
    d = k*factorial(m-1)
    u = 3**val(d)
    assert a%u == 0
    assert (a//u-b*(d//u))%3 == 0, m
print("PASS 242 depths")
