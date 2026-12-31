"""Compute the dimension before adjoining any Artin-Schreier roots."""
from cm_pairs import coefficient


def prime(p):
    return p > 1 and all(p % q for q in range(2, int(p**0.5)+1))


def test(p):
    H = coefficient(p, p-1)
    n = (p-1)//6
    assert not any(H[n+1:]) and H[n]
    H = [v*pow(H[n], -1, p) % p for v in H[:n+1]]

    def rem(v):
        a = list(v)+[0]*n
        for j in range(len(a)-1, n-1, -1):
            if a[j]:
                for i in range(n):
                    a[j-n+i] = (a[j-n+i]-a[j]*H[i]) % p
        return [c % p for c in a[:n]]

    def mul(u, v):
        a = [0]*(2*n-1)
        for i, x in enumerate(u):
            if x:
                for j, y in enumerate(v):
                    a[i+j] += x*y
        return rem(a)

    one, X = rem([1]), rem([0, 1])

    def power(z, e):
        v = one
        while e:
            if e % 2:
                v = mul(v, z)
            z = mul(z, z)
            e //= 2
        return v

    # v=J/3 in F_p[h]/H. Frobenius conditions hold simultaneously at
    # all roots, including those not defined over F_p.
    v = rem([c*pow(3, -1, p) % p for c in coefficient(p, p-2)])
    e = power(v, p-1)
    assert power(e, 4) == one
    assert power(X, p*p) == mul(X, mul(e, e))

    def dependence(seq):
        basis = {}
        for i in range(n+1):
            a = next(seq)[:]
            c = [0]*i+[1]+[0]*(n-i)
            for j, (row, vec) in basis.items():
                if a[j]:
                    c = [(x-a[j]*y) % p for x, y in zip(c, vec)]
                    a = [(x-a[j]*y) % p for x, y in zip(a, row)]
            if not any(a):
                return c[:i+1]
            j = next(j for j, x in enumerate(a) if x)
            t = pow(a[j], -1, p)
            basis[j] = ([x*t % p for x in a], [x*t % p for x in c])
        raise AssertionError

    def sequence(twisted):
        a = one
        while True:
            yield a
            a = mul(v, power(a, p) if twisted else a)

    m = dependence(sequence(False))
    d = dependence(sequence(True))
    if p % 4 == 1:
        assert len(m) == len(d)
    if p == 41:
        assert d == [34, 0, 21, 0, 38, 0, 1]
    return n, len(m)-1, len(d)-1


if __name__ == "__main__":
    print("p  Hasse degree  distinct slopes  wild rank (all poles)")
    for p in range(13, 200):
        if prime(p):
            print(p, *test(p))
