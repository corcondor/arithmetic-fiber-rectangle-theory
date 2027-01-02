"""Checks of reflection.md via the two-parameter tower. Python 3.10+."""
import sys
from math import factorial, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'equalmark'))
from weighted3 import tower

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def exact(n, d):
    q, r = divmod(n, d)
    assert r == 0
    return q


def value(poly, x):
    y = 0
    for a in reversed(poly):
        y = x*y+a
    return y


def interpolate(data):
    """Values on 1,2,... to ascending integral coefficients."""
    data = list(data)
    out, base = [0]*len(data), [1]
    for j in range(len(data)):
        step = exact(data[0], factorial(j))
        for i, u in enumerate(base):
            out[i] += step*u
        data = [y-x for x,y in zip(data,data[1:])]
        base = [x-(j+1)*y for x,y in zip([0]+base,base+[0])]
    return out


def divide(poly, r):
    """Exact division by c-r."""
    data = poly[:]
    for i in range(len(data)-2,-1,-1):
        data[i] += r*data[i+1]
    assert data[0] == 0
    return data[1:]


def split(poly, m):
    """Convert ascending coefficients to E(Y)+d*c*T(Y)."""
    out = [0]*len(poly)
    for a in reversed(poly):
        E = [a]+[0]*m
        J = [0]*(m+1)
        for i,r in enumerate(out):
            k = i//2
            if i % 2:
                E[k] += m*r
                E[k+1] += r
                J[k] -= (m-1)*r
            else:
                J[k] += r
        out = [v for pair in zip(E,J) for v in pair][:len(poly)]
    return out[::2], [exact(t, 2*m-1) for t in out[1::2]]


def verify(m):
    d = 2*m-1
    rows = list(tower(m+1, 1, 0))
    a, nxt = rows[m-1][0], rows[m][0]

    def g(c,b):
        return list(tower(m, c, b))[-1][1]

    def f(c,q):
        return g(c, q-2*(c-1))

    for q in range(m):
        for c in range(-m-1,m+2):
            assert f(c,q) == f(1-m-c,-d-q)
        assert f(1,q) == f(-m,q) == m*a
    F = interpolate(f(c,0) for c in range(1,2*m+4))
    F1 = interpolate(f(c,1) for c in range(1,2*m+4))
    assert F[-1] == F1[-1] == prod(range(1,2*m-2,2))
    assert F1[-2]-F[-2] == -2*(m-1)*prod(range(1,2*m-4,2))
    u = F[:]
    u[1] += a
    poly = divide(divide(u,0),-m)
    P = lambda c: value(poly,c)
    assert P(1) == a
    Psi = divide([-a]+poly,1)
    E,T = split(Psi,m)
    assert E[-1] == F[-1]
    assert T[-1] == -(m-1)*prod(range(1,2*m-4,2))
    for c in range(-m-1,m+2):
        Y = (c-1)*(c+m)
        assert value(Psi,c) == value(E,Y)+d*c*value(T,Y)
        if Y:
            assert (value(Psi,c)-exact(g(c,0)-m*a,Y)) % (2*(c-1)) == 0
            assert (value(Psi,c)-exact(g(1-m-c,0)-m*a,Y)) % (1+2*c) == 0
    deriv = [j*r for j,r in enumerate(F)][1:]
    assert value(deriv,1) == (3*m+1)*a
    assert value(deriv,-m) == -(3*m+1)*a+d*(m+1)**2*T[0]
    assert m*(3*a-P(-m)) == d*(m+1)**2*T[0]
    assert (P(-m)-3*a) % (d*(m+1)**2) == 0
    if m >= 2:
        assert P(1-m) == a-m*d*value(T,-m)
    left = (m+1)*P(-m-1)
    assert left == 2*(m+2)*P(2)-(m+3)*a-d*(m+2)*(m+3)*value(T,m+2)
    assert (left-(2*m*m*(m+2)-1)*a+nxt) % ((2*m+1)*(m+2)) == 0
    assert nxt == (2*m*(m+1)**2-m)*a-g(2,0)
    if m <= 3:
        print(f'm={m}, E={E}, T={T}')


if __name__ == '__main__':
    for m in range(1,11):
        verify(m)
    print('Reflection, leading terms, derivatives and congruences PASS')
