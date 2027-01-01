"""Centered exchange on the 3-edge star. Exact polynomial and spectral tests."""
from collections import Counter
from math import comb, factorial, prod
from fractions import Fraction as Q
from itertools import product
from cubic import cycles, order_trace

EDGES = [(0,1),(0,2),(0,3)]
IDENTITY = tuple(range(4))


def formal(order):
    # Each word contributes a sign and N**deg times a permutation, for
    # A = sum x_i (N P_i - I). Keep exponents of x_i separately.
    tab = {((0,0,0),0,IDENTITY):1}
    for k in range(1,order+1):
        new = Counter()
        for (occ, d, p), value in tab.items():
            for i, (_, j) in enumerate(EDGES):
                a = list(occ)
                a[i] += 1
                exps = tuple(a)
                u = list(p)
                u[0], u[j] = u[j], u[0]
                new[exps,d,p] -= value
                new[exps,d+1,tuple(u)] += value
        tab = new
        odd = Counter()
        if k % 2:
            for (a,d,p),value in tab.items():
                if all(x%2 for x in a):
                    odd[a,d+cycles(p)] += value
            yield k,{pair:c for pair,c in odd.items() if c}


def qubits(x):
    """16 by 16 matrix by a bit swap. No symmetric-group decomposition."""
    rows = [Counter() for _ in range(16)]
    for i in range(16):
        for j,w in enumerate(x,1):
            k = ((i >> j) ^ i) & 1
            rows[i][i ^ k ^ (k << j)] += 2*w
            rows[i][i] -= w
    return rows


def moments(x,n):
    a = qubits(x)
    y = [[int(i==j) for j in range(16)] for i in range(16)]
    for _ in range(n):
        y = [[sum(w*y[l][j] for l,w in a[i].items()) for j in range(16)] for i in range(16)]
        yield sum(y[i][i] for i in range(16))


def full(x,k):
    total = [0]*k
    for t in product([-1,1],repeat=3):
        for i,v in enumerate(moments([a*s for a,s in zip(x,t)],k)):
            total[i] += prod(t)*v
    return [Q(v,8*16*2**j*factorial(j)) for j,v in enumerate(total,1)]


def run():
    tabs = dict(formal(13))
    assert not any(tabs[k] for k in range(1,9,2))
    P = tabs[9]
    assert P == {((3,3,3),4+2*i):84*z for i,z in enumerate((160,-120,-72,35,-3))}
    print("trace of ninth power, normalized by 84 N^4: 160 -120 y -72 y^2 +35 y^3 -3 y^4")
    for n in range(2,35):
        y = n*n
        assert sum(v*n**d for (_,d),v in P.items()) == (
            84*n**4*(y-1)*(y-4)*(40+20*y-3*y**2))
    for k,v in tabs.items():
        t = Counter()
        for (a,d),b in v.items():
            t[a] += b * 2**d
        t = {a:b for a,b in t.items() if b}
        if k < 13:
            assert not t
        else:
            assert len(t) == 6
            for a,b in t.items():
                assert sorted(a) in ([3,3,7],[3,5,5])
                assert b == (3833856 if max(a)==7 else -3833856)
            print("SU2 power 13 coefficients for 733 and 553",t[7,3,3],t[5,5,3])
    assert Q(1916928,16*2**13*factorial(13)) == Q(1,425779200)

    # Equal strengths. Equality of 16 power sums suffices by Newton identities.
    spec = {(1,1,1): {3:5,1:6,-5:3,-3:2},
            (1,1,-1): {1:5,-1:3,3:1,-5:1}}
    for x,s in spec.items():
        for k,v in enumerate(moments(x,16),1):
            extra = 6*17**(k//2) if x[-1]<0 and k%2==0 else 0
            assert v==sum(i**k*j for i,j in s.items())+extra
        print("spectral power sums through 16",x,"OK")
    for x in [(1,1,1),(1,1,2),(1,2,3),(2,3,4)]:
        vals=full(x,13)
        assert not any(vals[:-1])
        assert vals[-1]==Q(prod(x)**3 * sum((x[i]**2-x[i-1]**2)**2 for i in range(3)),
                            425779200)
        print('SU2 star',*x,'degree 13',vals[-1])
    for n in (2,3,4):
        # Independent order average, now with three labeled copies per edge.
        z = order_trace(4,EDGES*3,[n])[n]/factorial(3)**3
        assert z==Q(sum(v*n**d for (_,d),v in P.items()),factorial(9)*n**13)
        print('cubic multiplicities N',n,'simultaneous',z,
              'ordered',Q(1-n*n,3*n**3)**3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
