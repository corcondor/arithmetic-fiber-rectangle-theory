"""Mod-7 certificate for the actual unequal mark c=1+x in V_m(c).

Python 3.10+, no packages. Coefficients are stored in increasing degree.
The order of the labels is retained in the Leibniz recurrences. All polynomials
here use the leading-symbol normalization of the mixed-moment paper.
"""

from functools import cache
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O.")


class P(tuple):
    def __new__(cls, value=0):
        if isinstance(value, int):
            value = [value]
        coeffs = [int(t) % 7 for t in value]
        while coeffs and not coeffs[-1]:
            coeffs.pop()
        return super().__new__(cls, coeffs)

    def __add__(self, other):
        a, b = self, P(other)
        r = list(a) + [0] * max(len(b) - len(a), 0)
        for i, z in enumerate(b):
            r[i] += z
        return P(r)

    __radd__ = __add__

    def __neg__(self):
        return P(-t for t in self)

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        other = P(other)
        c = [0] * (len(self) + len(other) - 1)
        for i, u in enumerate(self):
            for j, v in enumerate(other):
                c[i+j] += u*v
        return P(c)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        r = P(1)
        for _ in range(n):
            r = r*self
        return r

    def exact(self, other):
        other = P(other)
        assert other
        c = list(self)
        q = [0] * (len(self) - len(other) + 1)
        for i in reversed(range(len(q))):
            q[i] = c[len(other)+i-1]*pow(other[-1], -1, 7) % 7
            for j, a in enumerate(other):
                c[j+i] -= a*q[i]
        assert not P(c)
        return P(q)

    def val(self, u):
        out = 0
        for c in reversed(self):
            out = (out*u+c) % 7
        return out

    def order(self):
        return next(i for i, c in enumerate(self) if c)

    def code(self):
        return ''.join(map(str, self)) or '0'


x = P([0,1])


@cache
def edge(i, j, r, s):
    # The marked input has an extra frequency x but unchanged exponent.
    u, v = i+r*x, j+s*x
    a = u**2*(u*(4*j-4) - v*(4*i-2))
    b = v**2*(u*(4*j-2) - v*(4*i)) - (u+v)**2*(u*(4*j-4) - v*(4*i))
    return a, b


@cache
def flow(m, ell, mark):
    # m=0 computes D^ell U, m>=1 computes D^ell G_m.
    if m == ell == 0:
        return P(1)
    if m == 1:
        return (1+ell+mark*x)**4 * flow(0,ell,mark)
    brackets = int(m >= 2)
    n = ell if brackets else ell-1
    y = flow(m-1,ell+1,mark) if brackets else P(0)
    for k in range(n+1):
        i = m-1+k if brackets else 1+k
        j = n-k+1
        for r in range(mark+1):
            s = mark-r
            a = edge(i,j,r,s)[brackets]
            y += comb(n,k)*a*flow(m-1 if brackets else 0,k,r)*flow(0,n-k,s)
    return y


@cache
def W(m):
    f, g = flow(m,0,0), flow(m,0,1)
    assert len(f) <= 1 and g.val(0) == m*f.val(0) % 7
    v = (g+(1+x)*f).exact((1+x)*(m+1+x)) * ((-1)**(m+1)*pow(2,1-m,7))
    assert v.val(0) == (-1)**(m+1)*pow(2,1-m,7)*f.val(0) % 7
    return v


def orbit(pair, a, b, c):
    v, w = pair
    cells = {}
    vals = []
    while (v,w) not in cells:
        cells[v,w] = len(vals)
        vals.append(v)
        v, w = (a*v+b*w)%7, c*w%7
    return vals, cells[v,w]


def main():
    # Independent integer examples from direct endpoint grids in polar.py.
    for m, coeffs in [(2,[4,-2,6,2,-1]),(3,[-23,41,139,-28,-29,5,3]),
                      (4,[-4749,6762,-138,-5715,630,1089,-12,-102,-15])]:
        assert W(m) == sum(a*(1+x)**i for i,a in enumerate(coeffs))
    print("m=7 exceptional seed",W(7).code(),"value at t=3",W(7).val(2))
    assert W(7).val(0) == 3 and W(7).val(2) == 5
    witnesses = {}
    for r in (2,3,4,5,6,8,14):
        U, V = W(r), W(r+7)
        u, v = U.val(0), V.val(0)
        if u:
            c = v*pow(u,-1,7) % 7
            assert c in (1,4) and V-c*U
            A = (W(r+14)-c*V).exact(V-c*U)
            B = (V-A*U)*pow(u,-1,7)
            assert W(r+14) == A*V+B*v
        else:
            assert v == 0 and r in (6,8,14)
            assert U.order() == (1 if r == 6 else 2)
            A = V.exact(U)
            assert A.order() == 1 and len(A)==13
            B = P(0)     # only its product with u matters in this branch
            c = 0
        assert V == A*U+B*u
        print("r",r,"W",U.code(),"A",A.code(),"B",B.code(),"c",c)
        vals, pre = orbit((U.val(2),u), A.val(2), B.val(2), c)
        assert not pre and 0 not in vals
        print("A(2), B(2), W(0), cycle for t=3:",A.val(2),B.val(2),u,vals)
    for t in range(7):
        for m in range(2,16):
            if W(m).val(t-1)==0:
                witnesses[t] = m
                break
    assert witnesses == {0:9,1:6,2:15,4:8,5:2,6:5}
    print("witnesses (t, depth)",sorted(witnesses.items()))
    print("PASS")


if __name__ == '__main__':
    main()
