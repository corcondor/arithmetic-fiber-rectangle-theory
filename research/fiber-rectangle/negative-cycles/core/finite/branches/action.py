"""Frobenius on the six local classes in characteristic 41.
Uses only prime-field arithmetic. Matrices below are stored by rows.
"""
from math import lcm

p = 41
I = (1, 0, 0, 1)
O = (0, 0, 0, 0)


def m(a, b):
    w, x, y, z = a
    e, f, g, h = b
    return tuple(t % p for t in (w*e+x*g, w*f+x*h, y*e+z*g, y*f+z*h))


def lin(s, a, t=0, b=I):
    return tuple((s*x+t*y) % p for x, y in zip(a, b))


def val(a, t):
    u = 0
    for v in reversed(a):
        u = (u*t+v) % p
    return u


def test_hasse():
    # Compute both coefficients from the original cubic, leaving h formal.
    C = {(0, 0): 1}
    for _ in range(20):
        D = {}
        for (i, j), c in C.items():
            for k, l, a in [(0, 1, 1), (1, 0, -pow(3, -1, p)), (3, 0, 4)]:
                e = (i+k, j+l)
                D[e] = (D.get(e, 0)+a*c) % p
        C = D
    H = [C.get((40, j), 0) for j in range(7)]
    J = [C.get((39, j), 0) for j in range(8)]
    assert H == [33, 0, 5, 0, 12, 0, 30] and J == [0, 35, 0, 6, 0, 4, 0, 34]
    assert all(i > 40 or i < 39 or
               j <= 7-(i-39) or c == 0 for (i, j), c in C.items())
    assert pow(3, 20, p) == 40
    print("H and J:", H, J)
    print("h^2   j   v/h   v^2   h rational")
    for h2, j, ratio, v2 in [(32, 3, 26, 25), (10, 28, 32, 31), (15, 32, 38, 12)]:
        assert val(H[::2], h2) == 0
        assert (1-729*h2)*j % p == 1728 % p
        assert val(J[1::2], h2) % p == 3*ratio % p
        assert (ratio**2*h2-v2) % p == 0
        print(h2, j, ratio, v2, pow(h2, 20, p) == 1)
    assert (14**2 % p, 16**2 % p, 3*13**2 % p) == (32, 10, 15)
    assert (14*26 % p, 16*32 % p, 13*38 % p) == (36, 20, 2)
    assert 193*25**2 % p == 3  # from the class sum in Note XV


def poly(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] = (c[i+j]+x*y) % p
    return c


def powers():
    # The last two coordinates of the plane are gamma and gamma^41.
    F = (0, p-12, 1, 0)
    M = I
    data = []
    eigen = [5, -5, 20, -20]
    for k in range(1, 81):
        M = m(M, F)
        c = pow(eigen[0], k, p)
        if all(pow(t, k, p) == c for t in eigen) and M == lin(c, I):
            data.append((k, c))
    assert data == [(80, 1)]
    characteristic = poly(poly([-25, 0, 1], [-31, 0, 1]), [12, 0, 1])
    assert characteristic == [34, 0, 21, 0, 38, 0, 1]
    print("Frobenius polynomial, ascending:", characteristic)
    print("first scalar power (exponent, scalar):", data[0])
    v = [1]
    while v[-1] != 1 or len(v) == 1:
        v.append(v[-1]*(-12) % p)
    assert len(v) == 41 and len(set(v[:-1])) == 40
    assert lcm(20, 80) == 80
    print("wild order, tame degree, residue degree:", p**6, 20, 80)
    return F


def compare(F):
    A = (5, pow(24, -1, p), -195*pow(2, -1, p) % p, pow(8, -1, p))
    assert m(A, A) == lin(3, I) and (A[0]+A[3]) % p == 0
    i = 9
    assert i**2 % p == p-1
    T = (1, 8, 0, 8)
    assert m(T, F) == lin(2*i, m(A, T))
    Z = lin(pow(2, -1, p), lin(i, A, -1))
    assert Z == (22, 13, 2, 18)
    assert lin(1, m(Z, Z), 1, lin(1, Z, 1)) == O
    assert m(T, F) == lin(2, m(lin(2, Z, 1), T))
    Y = I
    for k in range(13):
        assert (1+Y[0]+Y[3]) % p == 3*(k % 3 == 0)
        Y = m(Y, Z)
    assert 192*41//8 == 984 and 984 % p == 0 and 574488 % p
    print("row major: C3", A, "F", F, "T", T, "Z", Z)
    print("T F = 18 C3 T = 2 (2 Z + I) T, Z^3=I, trace projector OK")


if __name__ == "__main__":
    test_hasse()
    compare(powers())
