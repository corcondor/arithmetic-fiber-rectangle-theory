"""Grouped four-row contractions at the next order. Pure integer Walsh sums."""
from collections import Counter
from itertools import combinations_with_replacement, product
from fractions import Fraction as Q
from weights import PAIRS, flats
from readout import walsh


def matrices():
    for e,o in ((12,12),(14,10),(14,8),(16,8)):
        for d in range(1+(e-o)//4):
            triples = (e-o)//2-2*d
            profiles = [(l,t) for l in range(6) for t in range(triples+1)
                        if 3<=l+triples-t+d<=5]
            for P in combinations_with_replacement(profiles,4):
                if sum(t for l,t in P)!=triples or sum(l+t for l,t in P)!=o:
                    continue
                degree = [l+triples-t+d for l,t in P]
                if e+(sum(a%2 for a in degree)+o)//2!=20:
                    continue
                yield P,d


def transform(v):
    x = v.copy()
    s = 1
    while s<len(x):
        for a in range(0,len(x),2*s):
            for i in range(a,a+s):
                x[i],x[i+s]=x[i]+x[i+s],x[i]-x[i+s]
        s *= 2
    return x


def sums(w,c,types):
    q = len(w)
    F = [x+c for x in w]
    powers = [[x**d for x in F] for d in range(6)]
    out = Counter()
    wanted = {p for P,d in types for p in P}
    for t in range(q):
        f = {}
        for i,j in wanted:
            L = powers[i]
            R = powers[j]
            f[i,j]=transform([x*R[z^t] for z,x in enumerate(L)])
        phase = [1-2*((u&t).bit_count()%2) for u in range(q)]
        for P,d in types:
            y = sum(e*a*b*r*s for e,a,b,r,s in zip(phase,*(f[p] for p in P)))
            assert y%q==0
            out[P,d] += (y//q)*(c+q*(t==0))**d
    return out


def direct(w,c,types):
    """Two sums over pairs with specified XOR, without Fourier transforms."""
    q = len(w)
    F = [x+c for x in w]
    powers = [[x**d for x in F] for d in range(6)]
    out = Counter()
    wanted = {p for P,d in types for p in P}
    index = [[x^t for x in range(q)] for t in range(q)]
    pairs = {P[i:i+2] for P,d in types for i in (0,2)}
    for t in range(q):
        f = {(i,j): [x*powers[j][z] for x,z in zip(powers[i],index[t])]
             for i,j in wanted}
        g = {}
        for p,r in pairs:
            x,y = f[p],f[r]
            g[p,r] = [sum(b*y[z] for b,z in zip(x,row)) for row in index]
        for P,d in types:
            x,y = g[P[:2]],g[P[2:]]
            out[P,d] += (q*(t==0)+c)**d*sum(b*y[z] for b,z in zip(x,index[t]))
    return out


def affine(m,f,g):
    """For each linear 3-space count every coset exactly once."""
    q = 1<<m
    total = a = b = 0
    for U in flats(m):
        seen = set()
        for x in range(q):
            if x in seen:
                continue
            L = [x]+[x^v for v in U]
            seen.update(L)
            mask = sum(1<<t for t in L)
            total += 1
            a += (f & mask).bit_count()%2
            b += (g & mask).bit_count()%2
    assert total == (q-1)*(q-2)*(q-4)//168*(q//8)
    return a,b


def small():
    # Verify all powers and shifts in the Walsh evaluation against literal sums.
    q = 8
    w = walsh(q,0x9c)
    c = 2
    M = list(matrices())
    A = sums(w,c,M)
    for P,d in M:
        v = 0
        for row in product(range(q),repeat=4):
            t = row[0]^row[1]^row[2]^row[3]
            k = (q*(t==0)+c)**d
            for z,(l,r) in zip(row,P):
                k *= (w[z]+c)**l*(w[t^z]+c)**r
            v += k
        assert v==A[P,d]
    print("literal four-row sums for q=8 OK")


def main():
    mats = list(matrices())
    assert len(mats)==len(set(mats))==24
    print("matrix count",len(mats))
    small()
    # Rational constants evaluated independently in mass.py.
    C = Q(3815639794998035389,4837294080)
    L = Q(355825567607894349343,330225942528)
    S = (((1,1),)*4,0)
    for f,g,a,t,b,s,c in PAIRS:
        assert 14*c*(a-b)+t-s==0
        D = sums(walsh(128,f),c,mats)
        E = sums(walsh(128,g),c,mats)
        assert D==direct(walsh(128,f),c,mats)
        assert E==direct(walsh(128,g),c,mats)
        print("all 24 sums by direct convolutions and Walsh inversion OK")
        bad = [H for H in mats if D[H]!=E[H]]
        assert bad==[S]
        u,v = affine(7,f,g)
        x = u-v+c*(a-b)
        y = 128*(1+c)*(a-b)
        assert D[S]-E[S]==-2688*128**4*x
        db = 7967232*128**4*(2*x-y)
        de = 128**4*(C*x-L*y)
        assert db and de
        print("c",c,"different matrix",S,"raw difference",D[S]-E[S])
        print("odd affine counts",u,v,"X",x,"Y",y)
        print("delta b20",db,"delta e20",de)


if __name__=="__main__":
    main()
