"""Rational endpoints, prime witnesses and small differences for short.md."""
from fractions import Fraction as F
from math import comb, isqrt, gcd

if not __debug__:
    raise RuntimeError("Use Python without -O.")


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def witnesses(u, rows):
    start = 12
    for a, b, t, p, w, q in rows:
        assert start == a <= b
        assert gcd(p-1, q-1) == 4 + 2*u
        for j, v in ((t,p), (w,q)):
            assert prime(v) and 2 <= j <= a and b+j+1 < v
            assert (j*j+u*j+1) % v == 0
            if u:
                assert v % 36 in (7,31) and not (a <= 2*j-1 <= b)
            else:
                assert v % 24 == 5
        start = b+1
    assert start == 2**40+1
    print('u, N range, pairs of prime witnesses:', u, (12,start-1), len(rows))


def small():
    n = 0
    for k in range(1,10):
        for D in range(4,6*k,2):
            for s in range(2,D,2):
                value = sum((-1)**i*comb(k,i)*F((2+i)**s-1,(2+i)**D-1)
                            for i in range(k+1))
                assert value
                n += 1
    print('N from 3 to 11, proper fractions:', n)


def tail():
    # T >= 4000, B=1.01T. Split the real bound into the T^2 term,
    # the T term (including 4 log B) and 1 for the possible midpoint.
    f = F(101,100)
    T = 4000
    assert f*T < 2**12
    # log(1.01*4000)<9 and log(1.01*T)/T decreases.
    error = f*f/4 + 4*f/T + f/4*(f/2 + (4+4*9)/T) + F(1,T*T)
    assert error < F(2,5)
    for u,delta,density,t in [(0,F(3,25),F(1,8),1), (1,F(4,25),F(1,6),2)]:
        need = F(2,5)*delta**2
        small_lower = delta*density*F(3,4)-F(4*t,840)
        large_lower = delta*density-F(2*t,840)-7*delta/277
        assert need < min(small_lower,large_lower)
        print('u, bad upper, lower (small extra prime), lower (large):',
              u, need, small_lower, large_lower)


if __name__ == '__main__':
    small()
    witnesses(0, [
        (12, 15, 10, 101, 12, 29),
        (16, 89, 14, 197, 10, 101),
        (90, 2310, 74, 5477, 69, 2381),
        (2311, 5132489, 2294, 5262437, 2266, 5134757),
        (5132490, 2**40, 1482826, 2198772946277, 1482614, 2198144272997)])
    witnesses(1, [
        (12, 24, 6, 43, 5, 31),
        (25, 40, 23, 79, 21, 463),
        (41, 76, 14, 211, 39, 223),
        (77, 1088, 38, 1483, 33, 1123),
        (1089, 2146, 1080, 166783, 1074, 1154551),
        (2147, 1119363, 1065, 1135291, 1058, 1120423),
        (1119364, 313207003200, 559658, 313217636623, 559649, 313207562851),
        (313207003201, 2**40, 1482810, 2198726978911, 1482773, 2198617252303)])
    tail()
