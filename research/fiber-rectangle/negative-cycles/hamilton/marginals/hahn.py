"""Exact summation certificates and independent marked-word enumeration.
Original idea by Yuta Shibahara (corcondor). Joint research with AI.
Python 3.10+, SymPy. Run with assertions enabled.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, perm

from sympy import Poly, QQ, symbols


def certificate(a, M, z):
    """The quadratic in the telescoping term, with a common denominator."""
    b, m = a-1, M+a
    den = (M-a)*(M+1-a)*(m-1)
    top = -((M-a*b)*(m-4)+2*(z-1)*((a-3)*M+a*b))
    p0 = -z*a*den
    pm = (z-M)*m*(a*(m-1)-3*M)*(M+1-a)
    return den, top, p0, pm


def polynomial_check():
    """All indeterminates free, including M. No sampling in this step."""
    j, a, M, z = symbols("j a M z")
    b, m = a-1, M+a
    den, top, p0, pm = certificate(a, M, z)

    def scaled(j):
        # M times the common denominator times P(j).
        return M*p0+j*(pm-p0)+M*top*j*(j-M)

    def numerator(j):
        nd = ((j+1)*(M-j-1)*(M-j-b*(a+j))
              + (z-j-1)*(a*(a+j)*(a+j+1)-3*m*(j+1)))
        return (M*den*(z-j)*nd
                + (b-j)*(a+j)*(z-j)*scaled(j+1)
                + j*(j+1)*(M-j-1)*scaled(j))

    def factor(j):
        return (j+1)*(M-j)*(M-j-1)

    test = (factor(0)*numerator(j)
            - factor(j)*(numerator(0)+factor(0)*M*top*(M-z+1)*j))
    assert Poly(test, j, a, M, z, domain=QQ).is_zero
    print("Cleared telescoping identity in Q[j,a,M,z]: zero")


def weights(b, M):
    return [Q((-1)**j*comb(b, j)*perm(b+j, j), perm(M, j)) for j in range(b+1)]


def T(b, M, z):
    return sum(A*comb(z, j) for j, A in enumerate(weights(b, M)))


def D(b, M, z, j):
    a, m = b+1, M+b+1
    return (1-Q(b*(a+j), M-j)
            + Q(z-1-j, (M-j)*(M-j-1))*(Q(a*(a+j)*(a+j+1), j+1)-3*m))


def direct(b, M, z):
    if not z:
        return 0
    return sum(A*comb(z-1, j)*D(b, M, z, j)
               for j, A in enumerate(weights(b, M)))


def reduced(b, M, z):
    if not z:
        return 0
    a = b+1
    den, top, p0, pm = certificate(a, M, z)
    slope = (M-z+1)*Q(top, den)
    p1 = Q(M*p0+pm-p0+M*top*(1-M), M*den)
    w0 = z*D(b, M, z, 0)+Q(b*a*z, M*(M-1))*p1
    return w0*T(b, M, z)/z+slope*(T(b, M, z)-T(b, M, z-1))


def words(b, M, z):
    """Count gaps of forced pairs and odd X incidences in binary words."""
    m = M+b+1
    t = u = 0
    for pairs in combinations(range(1, z+b+1), b):
        forced = {i-1 for i in pairs} | set(pairs)

        def value(x_slots):
            count = len(x_slots - forced)
            s = count + len(forced)
            term = (-1)**(s-1)*factorial(s-1)
            if count > 1:
                term -= comb(count, 2)*m*(-1)**(s-3)*factorial(s-3)
            return term*factorial(m-s)

        t += value({0})
        for mark in set(range(1, z+b+1)) - set(pairs):
            u += value({0} ^ {mark-1, mark})
    normal = (-1)**b*factorial(M)*factorial(b)
    return Q(t, normal), Q(u, normal)


def main():
    polynomial_check()
    count = 0
    for b, M, end in ((1, 6, 6), (2, 13, 10), (3, 8, 8),
                      (3, 60, 9), (4, 15, 10), (5, 22, 8)):
        for z in range(end+1):
            x, y = words(b, M, z)
            assert x == T(b, M, z)
            assert y == direct(b, M, z) == reduced(b, M, z)
            count += 1
    print("Direct unmarked and marked word sums:", count)
    print("a=4, M=60: z T U")
    for z in (0, 1, 30, 60):
        print(z, T(3, 60, z), direct(3, 60, z))
    assert direct(3, 60, 30) == Q(-992, 16815)
    assert [T(1, 2, z) for z in range(3)] == [1, 0, -1]
    count = 0
    for a in range(3, 31):
        b, M = a-1, 4**(a-1)-a
        for z in sorted({0, 1, 2, a, 9, M//2, M-1, M}):
            x = T(b, M, z)
            up = (z+1)*(M-z)*(T(b, M, z+1)-x)
            down = z*(M+1-z)*(T(b, M, z-1)-x) if z else 0
            assert up+down == -b*(b+1)*x
            u = direct(b, M, z)
            assert u == reduced(b, M, z)
            assert x or u
            count += 1
    print("Difference equation, reduction and non-simultaneous zeros:", count)


if __name__ == "__main__":
    main()
