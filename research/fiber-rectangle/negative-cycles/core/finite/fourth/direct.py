"""Exact check on the original grid. No reduction to leading symbols here."""
from functools import cache
from fractions import Fraction
from seeds import gap_polynomials, along_A, jet, companion
from mixed_check import flow

SEED = gap_polynomials()


def grid_test(word):
    @cache
    def depth(q):
        if isinstance(q,str):
            return 4 if q == 'E' else 1
        return sum(map(depth,q))

    @cache
    def degree(q):
        if isinstance(q,str):
            return {'A':2,'B':4,'E':8}[q]
        return sum(map(degree,q))

    R = depth(word)
    unit = (1,)+(0,)*R
    zero = (0,)*(R+1)

    def sub(a,b):
        return tuple(v-w for v,w in zip(a,b))

    def mul(a,b):
        return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(R+1))

    def total(xs):
        return tuple(map(sum, zip(*xs)))

    @cache
    def point(i):
        y = [i]
        for n in range(1,R+1):
            y.append(sum(y[j]*y[n-1-j] for j in range(n))-(R+1)*y[n-1])
        return tuple(y)

    @cache
    def power(i,j,t):
        if not t:
            return unit
        return mul(sub(point(j),point(i)),power(i,j,t-1))

    @cache
    def value(q,pts):
        if isinstance(q,str):
            result = [0]*(R+1)
            for exps, c in SEED[q]:
                term = unit
                for v,w,t in zip(pts,pts[1:],exps):
                    if t:
                        term = mul(term,power(v,w,t))
                for i,b in enumerate(term):
                    result[i] += c*b
            return tuple(result)
        f,g = q
        i,j = depth(f),depth(g)
        return total([insert(f,g,pts),sub(zero,insert(g,f,pts)),
                      mul(value(g,pts[:j+1]),value(f,pts[j:])),
                      sub(zero,mul(value(f,pts[:i+1]),value(g,pts[i:])))])

    def insert(f,g,pts):
        a = depth(f)
        return total(mul(sub(value(f,pts[i:i+a+1]),value(f,pts[i+1:i+a+2])),
                         value(g,pts[:i+1]+pts[i+a+1:])) for i in range(depth(g)))

    vals = value(word,tuple(range(R+1)))
    assert vals[:-2] == (0,)*(R-1) and vals[-1] == -(degree(word)+2*R-2)*vals[-2]
    return vals[-2:]


def repeat(n, x):
    for _ in range(n):
        x = ('A', x)
    return x


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for r,v in along_A(SEED['E'],9):
        poly = grid_test(repeat(r-4,'E'))
        assert poly[0] == v*2**(r-1)
        print('E with',r-4,'outer A, depth',r, 'last two terms',poly)
    K = companion(SEED['E'])
    for s,(t,v) in enumerate(flow(4),1):
        r = s+4
        kh = 5*jet(K)*v-(s+1)*t*jet(K,s+1,2)
        poly = grid_test(('E',repeat(s-1,'B')))
        assert poly[0] == -Fraction((r+1)*2**(r-1),4*r)*kh
        print('Mixed depth',r,'last two terms',poly)
    print('Direct polynomial checks passed.')

