"""MZVs from closed paths based at 1/2. Pure Python, no period tables.

1. Exact test of the missing-last-letter recursion on arbitrary rational
   noncommutative series, independently of the KZ equation.
2. Complex disks at fixed absolute scale, using integer arithmetic only.
   At each polygon segment the Taylor remainder has ratio <= 1/4.
3. A separate elementary nested sum with an integral tail.
"""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial


def words(n):
    for i in range(n + 1):
        yield from map(''.join, product('01', repeat=i))


def test_words(n):
    for c in '01':
        # Not necessarily group-like. Supply the pure powers explicitly.
        g = {w: Q((int('1'+w, 2)*67) % 37 - 19, 1+len(w)) for w in words(n)}
        g[''] = Q(1)
        # H g = g e_c. Form H by triangular right division.
        H = {'': Q(0)}
        for w in words(n+1):
            if w:
                H[w] = (g[w[:-1]] if w[-1] == c else Q(0)) - sum(
                    H[w[:i]] * g[w[i:]] for i in range(1, len(w)))

        @cache
        def restore(w):
            if not w.strip(c):
                return g[w]
            v = w+c
            return (restore(v[1:]) if w[0] == c else 0) + sum(
                H[v[:i]] * restore(v[i:]) for i in range(2, len(v)+1))
        assert all(restore(w) == g[w] for w in words(n))
    print("exact rational recovery, words through length", n, "both letters: OK")


UNIT = 1 << 256
K = 111


def up(a, b):
    return (a+b-1)//b


class Disk:
    """Closed Euclidean disk centered at (x+iy)/UNIT, radius r/UNIT."""
    __slots__ = ('x', 'y', 'r')

    def __init__(self, x=0, y=0, r=0):
        self.x, self.y, self.r = x, y, r

    def __add__(a, b):
        return Disk(a.x+b.x, a.y+b.y, a.r+b.r)

    def __neg__(a):
        return Disk(-a.x, -a.y, a.r)

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        # L1 bounds the Euclidean norm. Two component floors cost < 2.
        return Disk((a.x*b.x-a.y*b.y)//UNIT, (a.x*b.y+a.y*b.x)//UNIT,
                    2+up(a.mag()*b.r + (abs(b.x)+abs(b.y))*a.r, UNIT))

    def mag(a):
        return abs(a.x)+abs(a.y)+a.r

    def div(a, k):
        assert k > 0
        return Disk(a.x//k, a.y//k, 2+up(a.r, k))

    def scale(a, k):
        return Disk(a.x*k, a.y*k, a.r*abs(k))

    def contains(a, b):
        return (a.x-b.x)**2+(a.y-b.y)**2 <= (a.r+b.r)**2


ZERO, ONE = Disk(), Disk(UNIT)


def constants():
    # Exact alternating arctangent bounds and positive atanh series.
    def atan_bounds(n):
        s = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(70))
        return s, s+Q(1, 141*n**141)
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pl, ph = 16*a-4*d, 16*b-4*c
    # Disk enclosing 1/(2 pi i).
    low, high = int(UNIT/(2*ph)), int(UNIT/(2*pl))+1
    inv = Disk(0, -low, high-low)
    # -log(2). The omitted series is at most 9/8 times its first term.
    t = sum(Q(2, (2*k+1)*3**(2*k+1)) for k in range(90))
    err = Q(9, 4*181*3**181)
    loghalf = Disk(-int(UNIT*t), 0, 1+up(UNIT*err.numerator, err.denominator))
    return inv, loghalf


def contour(around, need):
    # Coordinates in units of 1/8. Rotate the same square by pi around 1/2
    # for the loop about 1. Every vertex is at least 4 units from 0 and 1.
    wds = sorted(need, key=lambda w: (len(w), w))
    idx = {w:i for i,w in enumerate(wds)}
    rule = [(int(w[0]), idx[w[1:]]) for w in wds[1:]]
    v = [ONE] + [ZERO]*len(rule)
    x, y = 4, 0
    for dx, dy in [(0,1)]*4+[(-1,0)]*8+[(0,-1)]*8+[(1,0)]*8+[(0,1)]*4:
        if around == '1':
            dx, dy = -dx, -dy
        coeff = []
        for i in (0,8):
            a = x-i
            den = a*a+y*y
            assert den >= 16
            coeff.append(Disk(UNIT*(a*dx+y*dy)//den,
                              UNIT*(a*dy-y*dx)//den, 2))
        tail = up(max(t.mag() for t in v), 3*4**K)
        total = v.copy()
        for k in range(K):
            # a_{w,k+1}=delta/(z0-i) (a_{tail,k} - k a_{w,k})/(k+1).
            v = [ZERO]+[(coeff[i]*(v[t]-v[j].scale(k))).div(k+1)
                        for j,(i,t) in enumerate(rule, 1)]
            total = [a+b for a,b in zip(total, v)]
        v = [ONE]+[Disk(t.x,t.y,t.r+tail) for t in total[1:]]
        x, y = x+dx, y+dy
    assert (x,y) == (4,0)
    return dict(zip(wds,v))


def recover(c, requested, inv, loghalf):
    need = {''}

    @cache
    def plan(w):
        if not w.strip(c):
            return
        v = w+c
        if w[0] == c:
            plan(v[1:])
        for i in range(2,len(v)+1):
            plan(v[i:])
            for j in range(i):
                need.add(v[j:i])
    for w in requested:
        plan(w)
    print("loop about", c, "Taylor words including empty", len(need))
    M = contour(c, need)

    @cache
    def power(w, k):
        if k == 1:
            return M[w]
        return sum((M[w[:j]]*power(w[j:],k-1)
                    for j in range(1,len(w)-k+2)), ZERO)

    @cache
    def H(w):
        return inv*sum((power(w,j).div(j).scale((-1)**(j+1))
                       for j in range(1,len(w)+1)), ZERO)

    @cache
    def g(w):
        if not w:
            return ONE
        if not w.strip(c):
            return (loghalf*g(w[1:])).div(len(w))
        v = w+c
        head = g(v[1:]) if w[0] == c else ZERO
        return head+sum((H(v[:j])*g(v[j:]) for j in range(2,len(v)+1)), ZERO)
    return g


def output(name, t, digits=35):
    # Report guaranteed common digits (truncation).
    assert abs(t.y) <= t.r
    a = (t.x-t.r)*10**digits//UNIT
    b = (t.x+t.r)*10**digits//UNIT
    assert 0 <= a == b, (name, a, b, t.r)
    print(name, str(a//10**digits)+'.'+str(a%10**digits).zfill(digits))


def elementary(N):
    # H_{n-1}(3) < 2, sum_{n>N} 2/n^5 <= 1/(2N^4).
    h = r = ZERO
    for n in range(1,N+1):
        r = r+h.div(n**5)
        h = h+ONE.div(n**3)
    return Disk(r.x,0,r.r+up(UNIT, 2*N**4))


def main():
    test_words(8)
    inv, loghalf = constants()
    targets = [(2,), (3,), (4,), (2,1), (3,2), (5,3), (2,3,3)]
    ww = [''.join('0'*(j-1)+'1' for j in ns) for ns in targets]
    g0 = recover('0', {w[i:] for w in ww for i in range(len(w))}, inv, loghalf)
    g1 = recover('1', {w[i:j] for w in ww for i in range(len(w))
                        for j in range(i+1,len(w)+1)}, inv, loghalf)

    @cache
    def phi(w):
        return g0(w)-sum((g1(w[:j])*phi(w[j:])
                         for j in range(1,len(w)+1)), ZERO)
    z = {ns:phi(w).scale((-1)**len(ns)) for ns,w in zip(targets,ww)}
    for ns in targets:
        output('zeta'+str(ns), z[ns])
    assert z[3,].contains(z[2,1])
    assert (z[2,]*z[2,]).scale(2).contains(z[4,].scale(5))
    direct = elementary(10000)
    output('direct zeta(5,3)', direct, 14)
    assert direct.contains(z[5,3])
    print("Euler relations and separate double-sum enclosure overlap: OK")


if __name__ == '__main__':
    main()
