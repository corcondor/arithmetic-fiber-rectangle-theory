"""Read the two prime tables. Run without -O, Python >=3.10."""
from collections import Counter
from math import comb, prod, isqrt
from fractions import Fraction
from pathlib import Path


def primes(n):
    return [p for p in range(5,n+1) if all(p%d for d in range(2,isqrt(p)+1))]


def read():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    lead = dict(tuple(map(int,l.split())) for l in Path('lead.txt').read_text().splitlines())
    assert list(lead) == primes(24999) and all(0<x<p for p,x in lead.items())
    table = {}
    for line in Path('spectrum.txt').read_text().splitlines():
        a,b = line.split('|')
        p,g,d,c,*u = map(int,a.split())
        w = list(map(int,b.split()))
        assert p not in table and lead[p] == c and d == p-(p+1)//3
        assert all(1 <= x <= p-2 for x in u+w)
        assert sorted(set(u)) == u and sorted(set(w)) == w
        table[p] = set(u),set(w)
    assert list(table) == primes(2500)
    old = {}
    for line in Path('../fifth/classes.txt').read_text().splitlines():
        p,*r = map(int,line.split())
        old[p] = r
    assert list(old)==primes(1499)
    for p,r in old.items():
        u,w = table[p]
        assert r == sorted({0,p-1}|u|w)
    spots = {}
    for line in Path('xcheck.txt').read_text().splitlines():
        p,*r = map(int,line.split())
        spots[p] = r
    assert sorted(spots) == [2447,2473,2477]
    for p,r in spots.items():
        u,w = table[p]
        assert r == sorted({0,p-1}|u|w)
    return table


def main():
    table = read()
    print('leading coefficient nonzero for',len(primes(24999)),'primes below 25000')
    for end in (1499,1999,2500):
        rows = {p:b for p,b in table.items() if p<=end}
        good = [p for p,(u,w) in rows.items() if not (u or w)]
        print('limit',end,'primes',len(rows),'good',len(good))
        print(*good)
        for col in zip(*rows.values()):
            print('zeros',sum(map(len,col)),'clean primes',col.count(set()))
        a = [len(u|w) for u,w in rows.values()]
        print('extra roots',sum(a),'histogram',sorted(Counter(a).items()))
        h = [sum(comb(x,j) for x in a) for j in range(6)]
        print('binomial totals',h,'lower bound',sum((-1)**j*t for j,t in enumerate(h)))
        print('cubic sum',sum((x-1)*(x-4)**2 for x in a),
              'outside 0,1,4',sum(x not in (0,1,4) for x in a))
        u0 = [len(u) for u,w in rows.values()]
        print('initial binomial totals',[sum(comb(x,j) for x in u0) for j in range(4)])
        density = prod(Fraction(2+x,p) for x,p in zip(a,rows))
        print('residual density < 10^-'+str(len(str(density.denominator//density.numerator))-1))
        aa = [(p,u) for p,(u,w) in rows.items() if u]
        print('adjacent collisions after skipping empty initial sets',
              [(p,q) for (p,u),(q,v) in zip(aa,aa[1:]) if u&v],'out of',len(aa)-1)


if __name__ == '__main__':
    main()
