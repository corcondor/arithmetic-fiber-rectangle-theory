"""Exact kernels of lists of homogeneous ordinary and Ihara polynomials.
Python 3.10+, SymPy. Inputs are tuples, not expression strings.
An integer b>0 is partial^(b-1) U. "E" is the exceptional element.
(F,G) is Ihara and (0,F,G) is the ordinary commutator.
The default returns relations between the input coefficients, including
dependencies already present before evaluation. Use polynomial=True
to separate those dependencies in gap coordinates.
"""
from functools import cache
from fractions import Fraction as Q
from sympy import Matrix, symbols, expand
from tower import check as t
from slopes import check as s

if not __debug__:
    raise RuntimeError("Enable assertions")


@cache
def exceptional():
    return tuple(s.exceptional().items())


@cache
def stats(word):
    if word == "E":
        return 12,4
    if type(word) is int and word >= 1:
        return word,1
    if not isinstance(word,tuple) or not (len(word)==2 or len(word)==3 and word[0]==0):
        raise ValueError("invalid word")
    a,b = map(stats,word[-2:])
    return a[0]+b[0],a[1]+b[1]


def with_E(word,u,seed,bracket,bit=1):
    if word == "E":
        # Dynkin's left bracketing of a primitive of length four.
        out = {}
        for h,c in exceptional():
            f = seed(h[0]+1,u)
            for power in h[1:]:
                f = bracket(f,seed(power+1,u))
            out = t.add((1,out),(Q(c,4),f))
        return out
    if type(word) is int:
        return seed(word,u)
    F,G=word[-2:]
    def apply(W,v):
        return with_E(W,v,seed,bracket,bit<<1)
    f,g = apply(F,u),apply(G,u)
    if len(word)==3:
        return bracket(f,g)
    def deriv(W,h):
        return t.extract(apply(W,t.add((1,u),(1,t.attach(bracket(h,u),bit)))),bit)
    return t.add((1,deriv(G,f)),(-1,deriv(F,g)),(1,bracket(g,f)))


@cache
def direct(word):
    return t.direct(word,phi=with_E,stats=stats)


@cache
def laurent(word):
    return t.laurent(word,phi=with_E,stats=stats)


@cache
def gaps(word, xs):
    """Original polynomial in consecutive gaps, with no leading-term reduction."""
    l = len(xs)
    assert stats(word)[1]==l
    if word=="E":
        return sum(c*prod_powers(xs,h) for h,c in exceptional())
    if type(word) is int:
        return xs[0]**(word-1)
    F,G=word[-2:]
    d=stats(F)[1]
    r=l-d
    fg=gaps(F,xs[:d])*gaps(G,xs[d:])
    gf=gaps(G,xs[:r])*gaps(F,xs[r:])
    if len(word)==3:
        return fg-gf
    def insert(P,Q,h):
        return sum((gaps(P,xs[i:i+h])-gaps(P,xs[i+1:i+h+1]))*
                   gaps(Q,xs[:i]+(sum(xs[i:i+h+1]),)+xs[i+h+1:])
                   for i in range(l-h))
    return insert(F,G,d)-insert(G,F,r)+gf-fg


def prod_powers(xs,h):
    value=1
    for x,j in zip(xs,h):
        value *= x**j
    return value


def matrix_of_columns(cols):
    keys=sorted(set().union(*(col.keys() for col in cols)))
    return Matrix(len(keys),len(cols),lambda i,j:cols[j].get(keys[i],0))


def classify(words,permanent=False,polynomial=False):
    """Return an evaluation matrix and bases as columns in input coordinates."""
    words=tuple(words)
    if len({stats(w) for w in words})!=1:
        raise ValueError("nonempty list with one weight and one depth required")
    w,d=stats(words[0])
    M=matrix_of_columns([laurent(W) for W in words]) if permanent else Matrix([[direct(W) for W in words]])
    ker=M.nullspace()
    if not polynomial:
        return M,ker
    xs=symbols('x0:'+str(d))
    from sympy import Poly
    P=matrix_of_columns([Poly(expand(gaps(W,xs)),*xs).as_dict() for W in words])
    relations=P.nullspace()
    assert all((M*v).is_zero_matrix for v in relations)
    # Keep a basis after mapping to actual polynomials.
    pivots=Matrix.hstack(*(P*v for v in ker)).rref()[1] if ker else ()
    return M,relations,[ker[i] for i in pivots]


def G(m):
    if m < 1:
        raise ValueError("m must be positive")
    f=5
    for _ in range(m-1):
        f=(3,f)
    return f


def H(m):
    return ("E",G(m-4))


if __name__=="__main__":
    for words in [[(3,9),(5,7)],[(3,11),(5,9)],[G(5),H(5)]]:
        M,relations,ker=classify(words,polynomial=True)
        print("input:",words)
        print("L:",M.tolist()[0])
        print("dependencies:",[list(v) for v in relations])
        print("kernel modulo dependencies:",[list(v) for v in ker])
    print("permanent kernel:",[list(v) for v in classify([(3,11),(5,9)],permanent=True)[1]])
