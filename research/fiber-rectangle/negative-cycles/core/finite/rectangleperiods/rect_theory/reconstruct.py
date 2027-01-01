"""Exact checks of the four-point sign, rectangle and six-point recovery."""
from itertools import combinations, permutations
from fractions import Fraction as F
from math import comb, prod


def face(t, q):
    a, b, c = t
    A, B, C = (b-a)**2, (c-b)**2, (a-c)**2
    return (C-A)*B**q + (A-B)*C**q + (B-C)*A**q


def delta(t, q):
    return sum((-1)**i * face(t[:i]+t[i+1:], q) for i in range(4))


def d(t):
    v = delta(t,2)
    assert v % 20 == 0
    return -v // 20


def expansion(t, q):
    a,b,c = (j-i for i,j in zip(t,t[1:]))
    X,Y,Z = (F(u,2)**2 for u in (a+2*b+c,a+c,a-c))
    def minor(j):
        p=q+1-j
        return X**p*(Y**j-Z**j)-Y**p*(X**j-Z**j)+Z**p*(X**j-Y**j)
    return -4*sum((comb(2*q,2*j)-comb(2*q,2*j-2))*minor(j)
                  for j in range(1,q//2+1))


def check():
    points=range(9)
    count=0
    for t in combinations(points,4):
        assert d(t) == prod(b-a for a,b in combinations(t,2))
        for q in range(2,11):
            assert delta(t,q)==expansion(t,q)<0
            count += 1
    print('Signed face expansion:',count)
    pairs=0
    for E in combinations(points,6):
        D={(i,j):d(tuple(s for s in E if s not in (i,j))) for i,j in combinations(E,2)}
        R=prod(D.values())
        Rv={i:prod(v for e,v in D.items() if i in e) for i in E}
        for (i,j),v in D.items():
            assert (j-i)**6 * (Rv[i]*Rv[j])**2 == v**6 * R
            pairs += 1
    print('Recovered edges:', pairs)
    count=0
    for i,j,k,l,e,f in permutations((0,1,2,3,5,8)):
        la=F(d((i,j,e,f))*d((l,k,e,f)), d((i,k,e,f))*d((l,j,e,f)))
        assert la==F((j-i)*(l-k),(k-i)*(l-j))
        count += 1
    la=F(1,4)
    assert 256*(1-la+la**2)**3/(la*(1-la))**2==F(35152,9)
    print('Oriented rectangles:',count)
    print('PASS')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
