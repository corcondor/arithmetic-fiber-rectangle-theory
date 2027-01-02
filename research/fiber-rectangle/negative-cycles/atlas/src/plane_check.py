"""Arbitrary precision reference oracle for fast_hull.py.

Proves a lower support inequality or returns an actual violating point.
No fixed-width arithmetic and no floating point. This implementation
omits the extra first derivative bound in the optimized C++ version.
"""
from itertools import combinations
from k4 import V

REV = (V[0], V[3], V[2], V[1])
WEIGHTS = (1, 2, 3) * 2


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo, self.hi = lo, lo if hi is None else hi

    def __add__(self, other):
        if isinstance(other, int):
            return Interval(self.lo + other, self.hi + other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, y):
        if isinstance(y, int):
            a, b = self.lo*y, self.hi*y
            return Interval(min(a, b), max(a, b))
        values = self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def square(self):
        x, y = self.lo**2, self.hi**2
        return Interval(0 if self.lo <= 0 <= self.hi else min(x,y), max(x,y))

    def width(self):
        return self.hi-self.lo

    def wide(self):
        return Interval(self.lo-2, self.hi+2)


def triple(g):
    p,q,r = g
    return [p+2*q+r, p+r, p-r]


def check(n, coefficients, P, T):
    a,b,c,d = coefficients
    ap,bp = P
    at,bt = T
    assert c>0 and ap>at and bp>bt
    # nodes, depth, leaves, by balancing, intervals, excluded, near S, near O
    stats = [0]*8

    def convex(t,u,h,vertices):
        for v,w in combinations(vertices,2):
            i, = (i for i in range(3) if v[i]==w[i])
            j,k = (i+1)%3,(i+2)%3
            tau2 = v[j]*t[j]-v[k]*t[k]
            Q2 = 4*a + 2*b*v[i]*t[i] + 2*c*(
                2*(t[i].square()-u[i].square())-u[j].square()-u[k].square()-4*h)
            if Q2.lo-c*tau2.square().hi <= 0:
                return False
        return True

    def prefix(t,u,h):
        t,u,h = [x.wide() for x in t], [x.wide() for x in u], h.wide()
        D = [x.square()-y.square()-h for x,y in zip(t,u)]
        dh = -2*c*sum(D)
        grad = []
        for vectors,r,sign in ((V,t,1), (REV,u,-1)):
            part = []
            for i in range(3):
                j,k = (i+1)%3,(i+2)%3
                part.append((2*a+sign*2*c*(D[j]+D[k]))*r[i] + b*r[j]*r[k])
            for v in vectors:
                grad.append(sign*dh+sum(a*g for a,g in zip(v,part)))
        m = min(x.hi for x in grad)
        return tuple(next((i for i,g in enumerate(grad[s:s+4]) if g.lo>m),4)
                     for s in (0,4))

    def visit(g,depth):
        stats[0] += 1
        stats[1] = max(stats[1],depth)
        X,Y = (sum(z.lo*w for z,w in zip(group,WEIGHTS)) for group in (g[:3],g[3:]))
        rem = n-X-Y
        if rem<0:
            return
        g = [Interval(z.lo,min(z.hi,z.lo+rem//w)) for z,w in zip(g,WEIGHTS)]
        widths = [w*z.width() for z,w in zip(g,WEIGHTS)]
        if X+sum(widths[:3])<Y:
            stats[5] += 1
            return
        t,u = triple(g[:3]),triple(g[3:])[::-1]
        h = Interval(2*X-n,n-2*Y)
        A = sum(z.square() for z in t+u)
        B = t[0]*t[1]*t[2]+u[0]*u[1]*u[2]
        D = [x.square()-y.square()-h for x,y in zip(t,u)]
        if not any(widths):
            if rem%4:
                return
            stats[2] += 1
            top = sum(x.lo*x.lo-y.lo*y.lo for x,y in zip(t,u))
            j = max(0,min(rem//4,(top-3*h.lo+12)//24))
            z = [x.lo*x.lo-y.lo*y.lo-h.lo-8*j for x,y in zip(t,u)]
            W = sum(z[i]*z[i-1] for i in range(3))
            if a*A.lo+b*B.lo+c*W < d:
                return [x.lo for x in g]+[j]
            return
        if (B.lo-bt)*(ap-at) >= (A.hi-at)*(bp-bt):
            stats[7] += 1
            return
        top = max(max(-x.lo,x.hi) for x in t+u)
        if 6*a-2*abs(b)*top-3*c*(A.hi+4*n) >= max(0,d):
            stats[6] += 1
            return
        if (a*A+b*B+c*sum(D[i]*D[i-1] for i in range(3))).lo>=d:
            stats[4] += 1
            return
        k,l = prefix(t,u,h)
        forbid = [i for i in range(6) if i%3 >= (k if i<3 else l)]
        if any(g[i].lo for i in forbid) or (
                max(k,l)<4 and sum(widths)-sum(widths[i] for i in forbid)<rem):
            stats[5] += 1
            return
        if (max(k,l)<4 and k+l<=4 and convex(t,u,h,V[:k]) and
                convex(u,t,-h,REV[:l])):
            stats[3] += 1
            return
        i = widths.index(max(widths))
        mid = (g[i].lo+g[i].hi)//2
        for new in (Interval(g[i].lo,mid),Interval(mid+1,g[i].hi)):
            violation = visit(g[:i]+[new]+g[i+1:],depth+1)
            if violation is not None:
                return violation
        return None

    start = [Interval(0,n//w) for w in WEIGHTS]
    return stats,visit(start,0)
