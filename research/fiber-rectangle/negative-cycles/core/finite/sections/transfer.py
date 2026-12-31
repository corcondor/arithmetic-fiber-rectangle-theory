"""The CM coefficients, the period, and the crossing digit.
Only integer and prime-field operations are used.
"""

from collections import Counter
from math import factorial
from states import read, pgcd
from clockwork import pairs, project, determinant
from math import isqrt
from powers import PERIOD, transform


P = 41
e = 16


def pole():
    # H(h), lambda(h)/h as polynomials in h^2.
    u = {(0,0): 1}
    for _ in range(20):
        v = Counter()
        for (i,j),c in u.items():
            for a,b,g in [(3,0,4),(1,0,-pow(3,-1,P)),(0,1,1)]:
                v[i+a,j+b] += c*g
        u = {key:c % P for key,c in v.items() if c % P}
    assert all((i+j) % 2 == 0 for (i,j) in u)
    H = [u.get((40,2*i),0) for i in range(4)]
    l = [u.get((39,2*i+1),0)*pow(3,-1,P) % P for i in range(4)]
    def ev(f, t):
        return sum(t**i*a for i,a in enumerate(f)) % P
    table = [(t, ev(l,t), 1728*pow(1-729*t,-1,P) % P, pow(t,20,P))
             for t in range(P) if not ev(H,t)]
    assert H[3] and len(table) == 3 and (15,38,32,40) in table
    assert [t for t,d,j,w in table if d == 38 and j == 32] == [15]
    print('H', H, 'lambda/h', l, 'columns h^2, ratio, j, Euler')
    for row in table:
        print(' ', row)
    return 15, 38


def level():
    P0 = PERIOD[P]
    D = P0//P
    assert D*P == P0 and D % P == 38 and D % 5 == 0
    print('D', D)
    h2, slope = pole()
    assert pow(e,5,P) == 1 and e != 1 and 2*e == 32
    assert h2 == e-1 == (-67) % P
    assert h2*D % P == 10*e % P
    # The full coefficient filter applies to 10*S, before division by 10.
    z = pairs()
    q, rows = read('phys41',P)
    a,b = project(q[1:], rows[1:])
    y,w = transform(a,P),transform(b,P)
    assert (y[0], w[0]) == (12,28)
    for (u,v,g,t),c,d in zip(z,y,w):
        assert t == slope*v % P
        assert c == (h2*u-10*v) % P
        assert d == h2*v % P
        assert D*d % P == 10*e*v % P
    # At fixed multiplier h^2 the translation is unique modulo 205.
    shifts = [j for j in range(205)
              if 10*h2*pow(e,j,P) % P == h2
              and 10*h2*pow(e,j,P)*j % P == (-10) % P]
    assert shifts == [13]
    c = shifts[0]
    assert 3*c*c % P == h2 and c*slope % P == 2 and (c+2) % P == h2
    assert pow(16,c,P) == 37
    print('phase', c, 'CM pair in units of Omega', c, c*slope % P,
          'normalized slopes', 21, 19, 11)
    print('lambda squared', slope*slope*h2 % P)
    print('first-coordinate difference in S', D*11 % P,
          'first-coordinate difference in the crossing', (-16)*D*11 % P)


def unit(n):
    z = 1
    while n:
        q, r = divmod(n, P)
        z = z*(-1 if q % 2 else 1)*factorial(r) % P
        n = q
    return z


def factors():
    for k in (1,2,3,40,41,42,91,92,205,1681,9000):
        M = -16*pow(4,k-1,P)*unit(k)**2 % P
        for j in range(1,8):
            m = k*P**j
            assert M == (-16*pow(4,m-1,P)*unit(m)**2*pow(m+1,-1,P)) % P
    q = {(-16*8*pow(e,j,P)) % P for j in range(5)}
    print('crossing difference frequencies', sorted(q))


def rigidity():
    # Phi_5(z) and 2430 z^2 + z - 864.  Column or row convention
    # makes no difference to this multiplication determinant.
    f = [-864, 1, 2430]
    a = [f+[0]]
    for i in range(3):
        b = [0]+a[-1]
        a.append([x-b[-1] for x in b[:4]])
    assert determinant(a) == 53777556765631 == 41**2*131*244209221
    for p in (41, 131, 244209221):
        assert all(p % j for j in range(2, isqrt(p)+1))
        g = pgcd([x % p for x in f],[1]*5,p)
        if p == 41:
            assert g == [37,15,1]
            roots = [10,16]
        else:
            assert len(g) == 2
            roots = [(-g[0]) % p]
        for z in roots:
            assert pow(z,5,p) == 1 and z != 1
            t = -10*z*pow(3,-1,p) % p
            assert (z*(1-729*t)-864) % p == 0
            w = pow(t,(p-1)//2,p)
            print('candidate p, z, t, Euler', p,z,t,w)
            if p == 41:
                assert (z,t) in [(10,35),(16,15)] and w == 40
            else:
                assert w == 1


if __name__ == '__main__':
    level()
    factors()
    rigidity()
