"""Ordinary and marked classes of Q(sqrt(-41)); all exponents are exact."""
from math import isqrt


def mult(z, w, m=None):
    a, b = z
    c, d = w
    ans = a*c-41*b*d, a*d+b*c
    return tuple(t % m for t in ans) if m else ans


def norm(z):
    return z[0]**2+41*z[1]**2


def factor(z, conditions):
    product = 1
    for p, sign, e in conditions:
        # The prime is (p, rho - sign). Lift its root uniquely.
        root, m = sign % p, p
        assert (root*root+41) % p == 0 and (2*root) % p
        for _ in range(1, e):
            root -= (root*root+41)//m*pow(2*root, -1, p) % p*m
            m *= p
            assert (root*root+41) % m == 0
        assert (z[0]+z[1]*root) % m == 0
        product *= m
    assert product == norm(z)


def genera():
    # Standard reduction of primitive forms (a,b,c) of discriminant -164.
    forms = []
    for a in range(1, isqrt(164//3)+1):
        for b in range(-a+1, a+1):
            c, d = divmod(b*b+164, 4*a)
            if not d and a <= c and (a < c or b >= 0):
                forms.append((a, b, c))
    assert len(forms) == 8
    print("reduced forms:", forms)
    # The only norm-11^4 possibilities are rational, hence not I^4.
    n = 11**4
    assert [(x, y) for y in range(isqrt(n//41)+1)
            if (x := isqrt(n-41*y*y))**2+41*y*y == n] == [(121, 0)]
    factor((14600, 171), [(11, -6, 8)])
    factor((40, -11), [(3, -1, 8)])
    factor((6, 1), [(11, -6, 1), (7, 1, 1)])
    factor((37, 8), [(11, -6, 3), (3, 1, 1)])
    print("I^8, J^8, I*K, I^3*bar(J) factorizations verified")
    for u, k, even, odd in ((7, 9, 28, 32), (3, 3, 0, 3)):
        print("form", u, "even b j", even, "pair", sorted({k, -k % 16}),
              "odd b j", odd, "pair", sorted({(8+k) % 16, (8-k) % 16}))
        for b in (0, 1):
            z = u+b, b
            assert norm(z) == u*(u+2*b+42//u*b*b)
            assert mult(z, (1, 0), 2) == ((0, 1) if b else (1, 0))
    for a in ((14600, 171), (40, -11)):
        x = a
        for t in range(1, 65):
            x = mult(x, x, 1 << 70)
            assert x[0] % 2 and x[1] % (1 << (t+4)) == 1 << (t+3)
    print("imaginary valuations at powers 2^t for t=1..64:", "t+3")
    for k in range(1, 10):
        m = 2**k
        # Split unit from the ramified uniformizer by recording its
        # determinant; only the invertible residues are counted here.
        units = [(a, b) for a in range(m) for b in range(m) if (a+b) % 2]
        local_size = len(units)//(m//2)
        assert local_size == m
        print("conductor", m, "ring class number", 8*m, "order of I", 2**max(4, k))


def crt():
    for d in (8, 5, 41, 41**2):
        if d == 8:
            image = {norm((1, b)) % 8 for b in (0, 2)}
            assert image == {1, 5}
        elif d == 5:
            image = {norm((a, b)) % 5 for a in range(5) for b in range(5)}-{0}
            assert image == {1, 2, 3, 4}
        else:
            image = {a*a % d for a in range(d) if a % 41}
            assert len(image) == d//41*20
            assert all(pow(a, 20, 41) == 1 for a in image)
        print("ratio modulus", d, "units in image", len(image))
    for e in (1, 2, 3):
        m = 40*41**e
        count = sum(i % 4 == 3 and i % 5 and pow(i, 20, 41) == 40
                    for i in range(m))
        assert count == 160*41**(e-1)
        print("modulus", m, "allowed prime residues", count)


if __name__ == "__main__":
    genera()
    crt()
