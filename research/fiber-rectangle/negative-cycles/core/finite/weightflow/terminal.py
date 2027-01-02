"""Rational audit for terminal.md. Python 3.10+, standard library.
Reads the earlier integer and grid evaluators. Assertions required.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Do not disable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rectangleperiods"))
from check import grid, recurrence


def path_check(m, d, T, trunc):
    """Mark the jump size in the integer recurrence, compare (2)-(3)."""
    s, e, alpha = d+2, d+T, Q(2, d+2)
    g = [0, 1]
    for M in range(2, m+1):
        g.append(sum(2*comb(M-2, l-1)*(M-l)**d*(2*l-s*(M-l))*g[l]*g[M-l]
                     for l in range(1, M)))
    gamma = [0]+[Q(abs(g[j]), (2*s)**(j-1)*factorial(j-1)**(d+1))
                 for j in range(1, m+1)]
    assert all(0 < v <= 1 for v in gamma[1:])
    rat = [0, 0]+[gamma[j]/gamma[j-1] for j in range(2, m+1)]

    def A(M, j):
        l, i = j+1, M-j-1
        return (i-alpha*l+(l-alpha*i)*Q(l, i)**d)/(M-1)/comb(M-1, j)**d

    @cache
    def R(M, k):
        u = sum(A(M, j)*gamma[j+1]/prod(R(M-h, k-j) for h in range(1, j+1))
                for j in range(k+1))
        assert abs(u-1) <= Q(1, 20)
        assert abs(u-rat[M]) <= Q(1, 2**k)
        return u

    for M in range(3, m+1):
        assert rat[M] == sum(A(M, j)*gamma[j+1]*gamma[M-j-1]/gamma[M-1]
                             / (1+(2*(j+1) == M)) for j in range(M//2))
    # X in (2) times M**e*g[M]. A path to m of displacement <= trunc
    # cannot visit an index smaller than m-trunc.
    lo = m-trunc
    H = {M: [M**e*g[M]]+[0]*trunc for M in range(lo, m+1)}
    for n in range(1, m):
        nxt = {}
        for M in range(max(n+1, lo), m+1):
            v = H[M][:]
            for l in range(1, min(M-n, M-lo)+1):
                i = M-l
                mult = (2*comb(M-n-1, l-1)*g[l] *
                        ((s*i+(T-2)*l)*M**d - (2*i+(T-2)*l)*l**d))
                K = (gamma[l]*gamma[i]/gamma[M]
                     * Q(comb(M-n-1, l-1), comb(M-2, l-1))
                     / comb(M-1, l-1)**d * Q(i, M)**T
                     * (s*i+(T-2)*l-(2*i+(T-2)*l)*Q(l, M)**d)/(s*(M-1)))
                assert K == Q(-mult*i**e*g[i], M**e*g[M])
                assert 0 <= K <= Q(1, 5000**l)
                for j in range(M-lo-l+1):
                    v[j+l] += mult*H[i][j]
            nxt[M] = v
        H = nxt
    L = recurrence(d+1, e+1, m)[-1]
    assert L*(-1)**(m-1) > 0
    if trunc == m-1:
        assert sum(H[m]) == L
        if m <= 6:
            assert grid(d+1, e+1, m) == L
        return
    J = m//20
    assert J == trunc and m >= 100
    X = [Q(v, m**e*g[m]) for v in H[m]]
    Y = [Q(1)]
    fac = Q(1)
    # The quotient of the marked path weights telescopes even when
    # some jumps have length > 1.
    for j in range(1, J+1):
        fac *= rat[m-j+1]/R(m-j+1, J)
        Y.append(X[j]*fac)
    D = [Q(0)]
    for j in range(1, J+1):
        D.append(Y[j]-sum(i*D[i]*Y[j-i] for i in range(1, j))/j)
    assert sum(abs(v)*8**j for j, v in enumerate(D)) <= Q(m, 100)
    assert sum(abs(v) for v in D) <= Q(m, 800)
    assert sum(abs(u-v) for u,v in zip(X,Y)) <= Q(20,19)*m*Q(1,2**J*5000)*Q(5000,4999)**(m+1)
    assert abs(Q(L, m**e*g[m])-sum(X)) <= Q(1, 8**(J+1))*Q(5000,4992)**m
    print(f'm={m} d={d} T={T} J={J} sign={(-1)**(m-1):+d} bits={abs(L).bit_length()} PASS')


def constants():
    # Elementary rational bounds for the exponential margins.
    def lo_exp(x, n=26):
        return sum(Q(x)**k/factorial(k) for k in range(n+1))
    def hi_exp(x, n=26):
        x = Q(x)
        assert 0 <= x < n+2
        return lo_exp(x, n) + x**(n+1)/factorial(n+1)/(1-x/(n+2))
    assert lo_exp(Q(240,23)) > 5000*Q(20,19)*Q(486,100)
    assert hi_exp(Q(2,5)) < Q(3,2)
    assert lo_exp(Q(1,50))*(1-Q(3,197)) > 1
    assert hi_exp(1) < Q(11,4)
    assert hi_exp(Q(68,100)) < 2 and hi_exp(2) < 8
    assert (2/lo_exp(Q(71,8))+Q(20,19)*200/5000/lo_exp(Q(649,200))) < Q(1,100)
    assert lo_exp(6) > 400


if __name__ == '__main__':
    constants()
    for h in range(2, 11):
        for v in (2, 4, 16):
            for gap in (12*h, 12*h+2):
                path_check(h, v, gap, h-1)
    print("54 complete marked recurrences, 30 independent grid comparisons PASS")
    for i, v, w in ((101,2,0), (120,4,2), (141,2,0), (102,12,4)):
        path_check(i, v, 12*i+w, i//20)
