"""Find ordinary two-letter formulas by finite exact relations at level four.
A dictionary represents a Q-linear form. All weights are divided by tau^w
(tau = 2*pi*i). A symbol records the real part AFTER division.
"""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from itertools import product

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def axpy(v, u, c=1):
    for k,x in u.items():
        y = v.get(k, 0)+c*x
        if y:
            v[k] = y
        else:
            v.pop(k, None)
    return v


ONE = {(): Q(1)}


def const(x):
    return {():Q(x)} if x else {}


@cache
def bern(n):
    if n == 0:
        return Q(1)
    return -sum(Q(comb(n+1,j), n+1)*bern(j) for j in range(n))


@cache
def single(n,x):
    """Li_n(i^x) / tau^n = c + b * f_n / tau^n. Second term pure imaginary."""
    x %= 4
    if n == 1 and x == 0:
        return Q(0),Q(0)
    B = sum(comb(n,j)*bern(j)*Q(x,4)**(n-j) for j in range(n+1))
    c = -B/(2*factorial(n))
    f = (1 if x == 1 else (-1)**(n-1) if x == 3 else
         0 if n%2 == 0 else 2**n if x == 2 else
         Q(2**(2*n-1),1-2**(n-1)))
    return c,Q(f)


def singles(s,x,t,y):
    a,b = single(s,x)
    c,d = single(t,y)
    z = const(a*c)
    if b*d:
        z[(1, min(s,t), max(s,t))] = b*d
    return z


def Z(s,t,x,y):
    x %= 4
    y %= 4
    a,b = (-x)%4, (-y)%4
    factor = (-1)**(s+t)
    if (a,b) == (x,y) and factor == -1:
        return {}
    if (a,b) < (x,y):
        return {(2,s,t,a,b):Q(factor)}
    return {(2,s,t,x,y):Q(1)}


def relations(n):
    for s in range(1,n):
        t = n-s
        for x,y in product(range(4), repeat=2):
            if (s,x) > (t,y):
                continue
            # Series product, with the regularization correction at (1,1).
            if (s,x,t,y) != (1,0,1,0):
                v = singles(s,x,t,y)
                axpy(v, Z(s,t,x,y), -1)
                axpy(v, Z(t,s,y,x), -1)
                axpy(v, const(single(n,x+y)[0]), -1)
                yield v
            # Integral product with ordinary shuffle regularization.
            v = singles(s,x,t,y)
            for k in range(t):
                axpy(v, Z(s+k,t-k,x,y-x), -comb(s-1+k,k))
            for k in range(s):
                axpy(v, Z(t+k,s-k,y,x-y), -comb(t-1+k,k))
            yield v
        # Distribution at the square.
        for x,y in product((0,1), repeat=2):
            if (s,x) == (1,0):
                continue
            v = Z(s,t,2*x,2*y)
            for a,b in product((0,2), repeat=2):
                axpy(v,Z(s,t,x+a,y+b),-2**(n-2))
            yield v


def radial(u,x):
    """Regularized radial transport, with zero logarithm at its endpoint."""
    r = sum(u)
    if not r:
        return ONE if not u else {}
    if r == 1:
        n = len(u)
        k = n-1-u.index(1)
        return (n,x,(-1)**(k+1)*comb(n-1,k))
    assert r == 2
    s = u.index(1)+1
    t = u.index(1,s)+1-s
    l = len(u)-s-t
    ans = {}
    for j in range(l+1):
        axpy(ans,Z(s+j,t+l-j,x,0),(-1)**l*comb(s+j-1,j)*comb(t+l-j-1,l-j))
    return ans


@cache
def chord(s,t):
    """Re of the chord entry / tau^(s+t)."""
    u = (0,)*(s-1)+(1,)+(0,)*(t-1)+(1,)
    out = {}
    for a in range(len(u)+1):
        for b in range(a,len(u)+1):
            if sum(u[a:b]):
                break
            f = (-1)**(len(u)-b)*Q(-1,4)**(b-a)/factorial(b-a)
            l, r = radial(u[:a],1),radial(u[b:][::-1],2)
            if isinstance(l,tuple):
                axpy(out,singles(l[0],l[1],r[0],r[1]),f*l[2]*r[2])
            elif l and r:
                axpy(out, l if r == ONE else r, f)
    return out


class Echelon:
    def __init__(self):
        self.base = {}
        self.sources = 0

    def reduce(self,v):
        while v:
            h = max(v)
            if h not in self.base:
                break
            axpy(v,self.base[h],-v[h])
        return v

    def add(self,v):
        self.sources += 1
        v = self.reduce(dict(v))
        if v:
            k = max(v)
            assert k, 'contradiction with a nonzero constant'
            self.base[k] = {a:b/v[k] for a,b in v.items()}
            return True
        return False

    def full(self,v):
        out = {}
        v = dict(v)
        while self.reduce(v):
            k = max(v)
            out[k] = v.pop(k)
        return out


def build(W):
    e = Echelon()
    for n in range(2,W+1):
        for v in relations(n):
            e.add(v)
    for n in range(2,W+1):
        for s in range(1,n):
            v = chord(s,n-s).copy()
            v[(0,s,n-s)] = Q(-1)
            assert e.add(v)
    assert all(k[0] >= 1 for k in e.base)
    return e


def test(W=8):
    e = build(W)
    print('equations',e.sources,'independent',len(e.base))
    for w in range(2,W+1,2):
        for s in range(2,w):
            z = e.full(Z(s,w-s,0,0))
            err = [k for k in z if k and k[0] > 0]
            print((s,w-s),len(z),'remaining',len(err),err[:4])
            if (s,w-s)==(5,3):
                print(z)
if __name__ == '__main__':
    test()
