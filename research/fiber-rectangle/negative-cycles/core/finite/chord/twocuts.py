"""Coradical order two. A normalized word has an implicit Tate power."""
from itertools import product
from fractions import Fraction as Q
from math import factorial
import chord as ch
import double as d

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def entries(u, c, t):
    # Two consecutive unipotent cuts followed by Tate evaluation.
    v = {}
    for (i,k), x, a in c.cuts(u):
        for (j,l), y, b in c.cuts(a):
            assert (k,l)==(0,0) and set(b) <= {-1}
            z = x*y*t**len(b)/factorial(len(b))
            if z:
                d.axpy(v,{(i,j):z})
    return v


def zeta(w, s, x=0, y=0):
    # Input D_{s,w-s}(i^x,i^y). Change the color alphabet here to
    # include the poles i^-x and i^(-x-y). Boundaries are roots.
    u = ch.word((s,w-s), (-x%4,(-x-y)%4))
    c = ch.Chord(2,0,end=0)
    c.start = None
    c.h = 1
    c.B = ch.Chord(2,0).B
    return entries(u,c,Q(0))


def echelon(w):
    mat = {}
    c = ch.Chord(2,0)
    for n in range(2,w+1):
        for s in range(1,n):
            v = entries(ch.word((s,n-s),(0,0)),c,Q(-1,4))
            v[(0,s,n-s)] = Q(-1)
            while True:
                key = max(v,key=lambda k:(sum(k),k) if len(k)==2 else (0,k))
                assert len(key)==2
                if key not in mat:
                    mat[key] = {k:x/v[key] for k,x in v.items()}
                    break
                d.axpy(v,mat[key],-v[key])
    return mat


def solve(v,mat):
    v = v.copy()
    while True:
        k = max((k for k in v if len(k)==2),key=lambda k:(sum(k),k),default=None)
        if k is None:
            return v
        d.axpy(v,mat[k],-v[k])


def test():
    w=8
    mat=echelon(w)
    e=d.build(w)
    print("weight",w,"rows",len(mat))
    for s in range(2,w):
        f = solve(zeta(w,s),mat)
        q = e.full(d.axpy(d.Z(s,w-s,0,0),f,-1))
        k=[(u,v) for u,v in q.items() if u and u[0]!=0]
        if (s,w-s)==(5,3):
            assert k==[((2,2,6,0,0),Q(5,2))]
        print((s,w-s),"two-cut terms",len(f),"open columns in the shuffle test",k)


if __name__ == '__main__':
    test()
