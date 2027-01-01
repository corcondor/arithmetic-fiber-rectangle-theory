"""Span of vectors obtained by varying a single temperature; exact arithmetic."""
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
from cubic import cycles


def powers(h,E,j,N,maxk=40):
    p={tuple(range(h)):1}
    for k in range(maxk+1):
        yield sum(v*N**cycles(s) for s,v in p.items())
        A=Counter()
        for s,v in p.items():
            for (a,b),w in zip(E,j):
                r=list(s)
                r[a],r[b]=r[b],r[a]
                A[tuple(r)]+=N*v*w
                A[s]-=v*w
        p=A


def signs(E,h):
    # All connected examples rooted at vertex 0
    return [[1-2*(((u>>a)^(u>>b))&1) for a,b in E]
            for u in range(0,1<<h,2)]


def row_rank(rows):
    piv={}
    for i,t in enumerate(rows):
        z=list(map(Q,t))
        for j,row in piv.items():
            if z[j]:
                z=[a-z[j]*b for a,b in zip(z,row)]
        if any(z):
            j=next(j for j,a in enumerate(z) if a)
            piv[j]=[a/z[j] for a in z]
        if len(piv)==len(t):
            return len(piv),i
    return len(piv),None


def fwht(v):
    v=v[:]
    d=1
    while d<len(v):
        for i in range(0,len(v),2*d):
            for a in range(i,i+d):
                b=a+d
                v[a],v[b]=v[a]+v[b],v[a]-v[b]
        d*=2
    return v


def test(h,E,N,strengths,equal=False):
    W=signs(E,h)
    seq=[list(powers(h,E,[a*b for a,b in zip(w,strengths)],N)) for w in W]
    dim,step=row_rank(zip(*seq))
    for row in zip(*seq):
        z=fwht(list(row))
        assert z==[sum((-1)**(i&j).bit_count()*v for j,v in enumerate(row))
                   for i in range(len(row))]
    assert (dim<len(seq)) if equal else (dim==len(seq))
    print("sites",h,"edges",len(E),"N",N,"strengths",*strengths,
          "dimension",dim,"first full prefix",step)


def run():
    star=[(0,i) for i in range(1,4)]
    K=list(combinations(range(4),2))
    test(4,star,2,[1]*3,True)
    for N in (2,3,5):
        test(4,star,N,[1,3,11])
        test(4,K,N,[1,2,5,11,23,47])
    path=[(i,i+1) for i in range(4)]
    test(5,path,2,[1,3,11,41])
    print("all span and transform checks passed")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
