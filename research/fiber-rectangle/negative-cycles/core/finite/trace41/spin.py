"""Exact comparison in the marked metric. No floating-point eigensolver."""
from fractions import Fraction as R
from math import isqrt

I = (1, 0, 0, 1)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def lin(u, a, v=0, b=I):
    return tuple(u*x+v*y for x, y in zip(a, b))


def transpose(x):
    a, b, c, d = x
    return a, c, b, d


def mod(x):
    return tuple(z.numerator*pow(z.denominator, -1, 41) % 41 for z in x)


def main():
    # Norm of alpha beta, and half the absolute trace on returning.
    n, b = 11*7, 40
    u, disc = n+b, n*n-b*b
    assert u == 117 and disc == 4329
    a = (u, 2, -b*u, -u)
    g = (n*u, u, u, 2)
    c = (5, R(1, 24), R(-195, 2), R(1, 8))
    assert lin(48, c, -3*41) == a
    assert g == (9009, 117, 117, 2)
    assert mul(a, a) == lin(disc, I) and mul(g, a) == mul(transpose(a), g)
    # P = (e1, 2 A e1 / delta), delta^2 = -1443, A = 48 C - 123 I.
    assert (-1443-19**2) % 41 == 0
    p = mod((1, R(2*a[0], 19), 0, R(2*a[2], 19)))
    F = (0, -12, 1, 0)
    assert p == (1, 8, 0, 8)
    Z = lin(R(1, 4), F, R(-1, 2))
    assert lin(1, lin(1, mul(Z, Z), 1, Z), 1) == (0,)*4
    assert mod(mul(p, F)) == mod(mul(lin(18, c), p))
    # Tangent basis (1, 18 Omega) giving the integral plane.
    assert (18*18*3+12) % 41 == 0
    assert mod(mul(p, Z)) == mod(mul(lin(R(9, 2), c, R(-1, 2)), p))
    assert (9**2+1) % 41 == 0
    for z in (F, lin(1, a)):
        print("matrix:", *z)
    print("metric:", *g)
    bias2 = R(mul(g, a)[0]**2, g[0]**2*disc)
    assert 1-bias2 == R(b*b, n*n)
    transition = R(3, 4)*(1-bias2)
    assert transition == R(1200, 5929)
    print("one-step loss for initial first marked vector:", transition)
    print("one-step loss for initial second marked vector:", R(3, 4))
    # Inverse test among p >= 5, p=1 mod 4, with a nonscalar
    # degree 3^8 return. The denominator in the ratio is any integer.
    possible = []
    for t in range(1, 82//b+1):
        v = 3**8-(t*b)**2
        for y in range(1, isqrt(v)+1):
            if v % (y*y):
                continue
            q = v//(y*y)
            if q > 3 and q % 4 == 1 and all(q % j for j in range(2, isqrt(q)+1)):
                possible.append((q, t*n, t*b, y))
    assert possible == [(41, 77, 40, 11)]
    print("(p, norm, absolute half-trace, |pi coefficient|):", possible)


if __name__ == "__main__":
    main()
