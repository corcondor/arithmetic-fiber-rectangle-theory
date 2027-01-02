"""Exact checks of deformation.md. Python 3.10+, standard library.
Run in this directory with ../sixth/spectrum.txt from the sixth note.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path


def original(p):
    w, square = [0, 1], [0, 0]
    for n in range(2, p+1):
        square.append(sum(w[i]*w[n-i] for i in range(1,n)) % p)
        w.append(sum(j*(3-2*j)*w[n+1-j]*square[j]
                     for j in range(2,n+1)) * pow(2,-1,p) % p)
    return w


def kernel(w,p):
    square = [sum(w[i]*w[n-i] for i in range(1,n)) % p for n in range(p+2)]
    return [0]+[sum(w[i]*square[n+2-i] for i in range(1,n+1)) % p
                for n in range(1,p+1)]


def initial(w,k,p):
    b = w
    for _ in range(3):
        b = [sum(w[n+1-i]*i*b[i] for i in range(1,n+1)) % p for n in range(p)]
    ans = [0]
    fact = 1
    for j in range(1,p):
        ans.append(b[j]*pow(fact,-1,p)%p)
        fact = fact*j % p
        for n in range(p-1,j,-1):
            b[n] = ((n-j)*b[n]+2*(n+1)*sum(i*i*b[i]*k[n-i] for i in range(j,n))) % p
    return ans


def f(j):
    return 2*j*j*(j+1)


def poly(k,p,j,l,sgn):
    # For sgn = +1, sum paths going up from j. For -1 read in reverse.
    a = [1]
    for d in range(1,l+1):
        c = sum(a[d-i]*k[i] for i in range(1,d+1))
        a.append(-sgn*pow(d,-1,p)*f(j+sgn*d)*c % p)
    return a


def multiplier(k,p,j):
    a = poly(k,p,j,p-1,1)
    return -4*f(j)*sum(a[i]*k[p-i] for i in range(p)) % p


def responses(k,p,j,m):
    a = poly(k,p,j,m,1)
    b = poly(k,p,j,m,-1)
    return [sum(a[i]*b[d-i] for i in range(d+1)) % p for d in range(m+1)]


def rank(rows,p):
    pivots = {}
    for row in rows:
        for c,a in enumerate(row):
            if not a:
                continue
            if c in pivots:
                row = [(x-a*y)%p for x,y in zip(row,pivots[c])]
            else:
                inv = pow(a,-1,p)
                pivots[c] = [x*inv%p for x in row]
                break
    return len(pivots)


def field_moments(p,rows):
    for size in range(1,6):
        counts = Counter()
        for subset in combinations(rows,size):
            r = rank([row[:-1] for row in subset],p)
            if r==size or rank(subset,p)==r:
                counts[r] += 1
        value = sum(Fraction(n,p**r) for r,n in counts.items())
        print(p, size, str(value), str(Fraction(comb(p-2,size),p**size)))


def check(p,u,v):
    w = original(p)
    k = kernel(w,p)
    first = initial(w,k,p)
    assert first[-1]==0
    assert u == [j for j in range(1,p-1) if not first[j]]
    ls = [multiplier(k,p,j) for j in range(1,p-1)]
    assert v == [j for j,y in enumerate(ls,1) if not y]
    for j in range(3,p-1):
        if (j*j+1)%p:
            continue
        w2 = w.copy()
        w2[j-1] += 1
        slope = initial(w2,kernel(w2,p),p)[j]-first[j]
        assert ((j-1)*slope-12*j-18)%p==0
    if p<17:
        return
    rows = []
    k2 = k.copy()
    for l in range(6):
        k2[p-l] = (k2[p-l]+l**3+1)%p
    for j,y in enumerate(ls,1):
        q = responses(k,p,j,5)
        shifted = multiplier(k2,p,j)
        assert (shifted-y+4*f(j)*sum(a*(l**3+1) for l,a in enumerate(q)))%p==0
        rows.append(q+[y*pow(4*f(j),-1,p)%p])
    for l in range(1,6):
        col = [row[l] for row in rows]
        for _ in range(2*l):
            col = [(b-a)%p for a,b in zip(col,col[1:])]
        top = (-2)**l*comb(3*l+3,l)
        for d in range(1,2*l+1):
            top = top*d%p
        assert set(col)=={top%p}
    if 17<=p<=29:
        field_moments(p,rows)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    table = Path('../sixth/spectrum.txt').read_text().splitlines()
    print('p order conditional_multiplier_moment full_rank_reference')
    tested = []
    for line in table:
        a,b = line.split('|')
        p,_,_,_,*u = map(int,a.split())
        if p>101:
            break
        check(p,u,list(map(int,b.split())))
        tested.append(p)
    print('matched original sets',len(tested),'primes',tested[0],tested[-1])
    print('six simultaneous highest-k shifts and leading coefficients passed from 17 to 101')


if __name__=='__main__':
    main()
