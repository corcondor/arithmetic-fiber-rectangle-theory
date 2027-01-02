"""Reproducible arithmetic checks for disks.md. No zero search.
These finite tests are independent of the asymptotic argument.
"""
from math import comb, isqrt, factorial
from fractions import Fraction
from check_decoder import coeff
from verify import dual, residue


def choose(x, r):
    return comb(x, r) if x >= 0 else (-1)**r * comb(r-1-x, r)


def removed(n, r, d):
    if n == d:
        return Fraction((-1)**(r-1-d), r*comb(r-1, d))
    return Fraction(choose(n, r), n-d)


def precision(m):
    """Return K_m and the number of low bits sufficient to certify zero."""
    assert m >= 1
    r = m-1
    K = 1 if m == 1 else (3*m)**3 * (90*m)**r * factorial(r)**2
    return K, K.bit_length() - (r - r.bit_count())


def compare():
    print("m g 2^-g*c mod 16")
    for m, _, terms in dual(89):
        K, Q = precision(m)
        c = sum(terms)
        integer = c*factorial(m-1)
        assert integer.denominator == 1 and abs(integer) <= K
        assert (residue(c,Q) == 0) == (integer == 0)
        if m not in (1, 2, 3, 9, 41, 50, 89):
            continue
        lam, p, M = coeff(m, 12)
        r, T = m-1, (m-lam) % (1 << p)
        n = r+T
        g, q = (r & T).bit_count(), 4
        target = g+q
        assert target <= 12 and target + r.bit_length() <= p
        mod = 1 << target
        small = sum(h*choose(n-i, r) for i,h in M.items() if -4*q-8 < i < 4*q+16)
        total = sum(h*choose(n-i, r) for i,h in M.items())
        assert small % mod == total % mod == residue(sum(terms), target)
        assert small % (1 << g) == 0
        print(m, g, small % mod >> g)
        # The polynomial identity holds for any finite choice of multipliers.
        # Test also the entire exceptional locus of the binomial denominator.
        tails = [(-1)**(d+1)*r*comb(r-1,d)*sum(
            h*comb(r+i-d-1,i-d-1) for i,h in M.items() if i>d) for d in range(r)]
        pos = sum(h for i,h in M.items() if i>0)
        for x in [n, *range(r)]:
            pol = pos*choose(x, r)+sum(t*removed(x,r,d) for d,t in enumerate(tails))
            assert pol == sum(h*choose(x-i,r) for i,h in M.items() if i>0)
    print("Exact sum, shortened window, polynomial specialization, integer bound PASS")


def limits(L):
    # u is only advanced when u<L. Avoid computing huge powers for large u.
    u, J = 4, 0
    while u < L:
        J += 1
        u = isqrt(1 << u)+1
    B = (L-4)*J
    n = 4*(B+L+2)
    return J,B,n


def parameters():
    print("L J B n q")
    for L in (4, 8, 16, 32, 64, 128, 1024, 4096):
        J,B,n = limits(L)
        assert 7*(n+1)+4 > 8*(L+B)
        assert 3*(n+1)-12 > 8*B
        print(L,J,B,n,B+L+2)
    for t in range(4,257):
        assert 2**t >= t*t
        assert 7*(t*t+1)+4-8*(t+1) > 4*(t-2)*(t-3)
    print("Cutoff inequalities PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    compare()
    parameters()
