"""Check the Newton coefficients and their shifted differences.

All comparisons to the reduced ring use exact integer coefficients
at the input. Do not replace 2R by zero before the reduction.
"""
from math import comb
from functools import cache


def verify(M=24, N=100):
    if not __debug__:
        raise RuntimeError("Use assertions")
    assert N % 2 == 0
    mask = (1 << N//2)-1

    def square(a):
        return [sum(a[i]*a[j-i] for i in range(j+1)) for j in range(N)]

    @cache
    def root(i):
        c = [i]
        for j in range(1, N):
            c.append(sum(c[k]*c[j-1-k] for k in range(j))-(i if j==1 else 0))
        return c

    @cache
    def q(i,j):
        return square([x-y for x,y in zip(root(j),root(i))])

    def reduced(v):
        ans = [0,0]
        for j,x in enumerate(v):
            w = (j+1)//2
            assert x % 2**w == 0
            ans[j%2] |= ((x >> w) & 1) << (j//2)
        return tuple(ans)

    def c(a,l,shift):
        terms = [(q(shift,shift+2*j+a),(-1)**(l-j)*comb(l,j))
                 for j in range(l+1)]
        v = [sum(t[i]*b for t,b in terms) for i in range(N)]
        assert all(x % 2**l == 0 for x in v)
        return [x >> l for x in v]

    def prod(a,b):
        w = 0
        while a:
            if a & 1:
                w ^= b
            a >>= 1
            b <<= 1
        return w

    eta = 0
    i = 1
    while i < N//2+1:
        eta |= 1 << i
        i *= 2
    mask2 = (mask << 1) | 1
    v = 1
    for l in range(M+1):
        reduced(c(0,l,0))
        cn = c(1,l,0)
        u = reduced(cn)
        if not l:
            assert u == (1,0)
        else:
            hidden = v
            v = prod(v, eta) & mask2
            a = v ^ (2 if l == 1 else 0)
            b = v ^ (hidden if l % 2 else 0) ^ int(l == 1)
            assert (a | b) & 1 == 0
            assert u == (a >> 1,b >> 1), l
        if l % 2 == 0:
            dif = [x-y for x,y in zip(c(1,l,1),cn)]
            assert all(x % 2 == 0 for x in dif)
            assert reduced([x//2 for x in dif]) == reduced(c(1,l+1,0))

    # d^2 b by two forward moves, without the expression through eta.
    num = [x-2*y+z for x,y,z in zip(q(2,3),q(1,2),q(0,1))]
    assert all(x % 4 == 0 for x in num)
    val = reduced([x//4 for x in num])
    inv = 1
    for _ in range(N//2):
        inv = 1 ^ (prod(inv,eta) & mask)
    target = prod(prod(prod(eta,eta),eta),inv) & mask
    assert val == (target,target)
    print("Newton shifts through",M,"R degrees",0,"to",N-1)
    print("d c_1,2l = c_1,2l+1 for", M//2+1, "values")
    print("d^2 b even/odd", *(hex(x) for x in val))
    print("PASS")


if __name__ == "__main__":
    verify()
