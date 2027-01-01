"""Whole cross matrix at fixed (m,D), checked against face deletion."""
from math import comb, prod
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Do not disable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods'))
from period import cut


def cross(m, p, d, D):
    r = m-1
    q, e = D-r*p, D-r*d
    assert min(p, d) > 0 and p < q and d < e
    if p >= d:
        return (comb(q, d)-comb(p, d))*comb(p, d)**(r-1)
    if r*(d-p) >= d:
        return 0
    return (comb(q, d)-comb(q, e))*prod(comb(p, h*(d-p)) for h in range(1, r))


def literal(m, p, d, D):
    r = m-1
    q, e = D-r*p, D-r*d
    return -sum((-1)**(r-s)*comb(r, s)*cut(
        (p,)*s+(q,)+(p,)*(r-s), (e,)+(d,)*r) for s in range(m))


def nonsingular(a, p):
    """p is a known prime. Nonzero mod p certifies nonzero over Q."""
    n = len(a)
    for j in range(n):
        i = next((i for i in range(j,n) if a[i][j] % p), None)
        if i is None:
            return False
        a[j], a[i] = a[i], a[j]
        h = pow(a[j][j], -1, p)
        for i in range(j+1, n):
            w = h*a[i][j] % p
            if w:
                for k in range(j+1,n):
                    a[i][k] = (a[i][k]-w*a[j][k]) % p
    return True


def run():
    tests = 0
    for m in range(2,9):
        for D in range(2*m+2,12*m+3,2):
            L = range(2,(D-1)//m+1,2)
            for p in L:
                for d in L:
                    assert literal(m,p,d,D) == cross(m,p,d,D)
                    tests += 1
            cut.cache_clear()
    print("Literal cut entries:",tests,"PASS")
    assert [[cross(2,p,d,10) for d in (2,4)] for p in (2,4)] == [[27,42],[9,14]]
    print("Depth 2, D=10: determinant zero")
    count = large = 0
    for m in range(3,33):
        for D in range(2*m+2,431,2):
            L = range(2,(D-1)//m+1,2)
            count += 1
            if len(L)<m:
                # The gap argument applies over the integers.
                assert all((m-1)*2 >= d for d in L)
                continue
            large += 1
            rows = [[cross(m,p,d,D) for d in L] for p in L]
            for i,p in enumerate(L):
                for j,d in enumerate(L):
                    if p!=d and rows[i][j]%2:
                        assert p & ((p^d) & -(p^d))
            assert nonsingular(rows,998244353), (m,D)
    print(f"All outer weights with a<b at each (m,D), 3<=m<=32, 2m<D<=430")
    print(f"Full rank: {count}/{count} ({large} by modular elimination, rest by gaps)")
    for m in (3,5,7,9,11):
        D=512
        L=range(2,(D-1)//m+1,2)
        assert nonsingular([[cross(m,p,d,D) for d in L] for p in L],2)
        print("D=512 depth",m,"odd determinant of size",len(L))


if __name__ == '__main__':
    run()
