"""First surviving empirical moment and the paired radical field."""
from functools import cache
from math import comb, factorial
from linear import literal


def ordered(m):
    """Cyclic deletions on the centered grid (without symmetric simplifications)."""
    k = m+1

    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def mul(a, b):
        return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(m+4))

    @cache
    def A(i):
        a = [i]
        for j in range(m+3):
            a.append(sum(a[r]*a[j-r] for r in range(j+1))-k*a[j])
        return tuple(a)

    @cache
    def q(i, j):
        a = sub(A(i), A(j))
        return mul(a, a)

    @cache
    def f(t):
        if len(t) == 2:
            return mul(q(*t), q(*t))
        sums = []
        for j, i in enumerate(t):
            left = q(t[j-1], i)
            right = q(i, t[(j+1) % len(t)])
            sums.append(mul(sub(left, right), f(t[:j]+t[j+1:])))
        return tuple(map(sum, zip(*sums)))

    a = f(tuple(range(k)))
    b = f(tuple(range(1, k+1)))
    assert all(u == (-1)**(m-1+j)*v for j, (u, v) in enumerate(zip(a, b)))
    f.cache_clear()
    return a, sub(a, b)


def variations(m):
    k = m+1

    @cache
    def branch(mask):
        # z=tau/2. Each q has first variation -2(i+j) for opposite signs.
        return literal(m, lambda i: -1 if mask >> i & 1 else 1, 2)[1]

    support = {}
    for s in range(1 << m):
        left = branch(2*s)
        right = branch(s)
        if left != right:
            support[s] = left-right
    expected = {1 << (i-1): -2*(-1)**i*k*comb(m-1, i-1)
                for i in range(1, k)}
    assert support == expected, (support, expected)
    return len(support)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for m in range(1, 10):
        f, w = ordered(m)
        d = next(j for j, v in enumerate(f) if v)
        assert d >= m-1 and d % 2 != m % 2
        assert not any(w[:d+1])
        assert w[d+1] == -4*(m+1+d)*f[d]
        assert w[d+2] == 0
        out = (-1)**m*factorial(m)*w[d+1]
        print("depth", m, "d", d, "degree", 3*m+d+3, "projected", out,
              "next radical coefficient", w[d+3])
        if 2 <= m <= 7:
            print("paired support", variations(m))
    print("PASS")


if __name__ == "__main__":
    main()
