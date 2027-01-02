"""Exact binomial moments of the distinguished series, not a random model."""
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt,comb,prod,factorial


def read():
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    lead = dict(tuple(map(int,l.split())) for l in Path('../sixth/lead.txt').read_text().splitlines())
    data = {}
    for file,lo,hi in (('../sixth/spectrum.txt',5,2500),('primes.txt',2501,5000)):
        ps = []
        for row in Path(file).read_text().splitlines():
            a,b = row.split('|')
            p,g,d,h,*u = map(int,a.split())
            w = list(map(int,b.split()))
            assert d==p-(p+1)//3 and 0<=g<p and h==lead[p] and h
            assert u==sorted(set(u)) and w==sorted(set(w))
            assert all(1<=x<=p-2 for x in u+w)
            ps.append(p)
            data[p]=set(u),set(w)
        assert ps==[i for i in range(lo,hi+1) if all(i%j for j in range(2,isqrt(i)+1))]
    return data


def lower(x):
    return Q((1-x)*(x-3)**2*(x-6)**2,324)


def upper(x):
    return Q((x-2)**2*(x-5)**2,100)


def newton(f):
    return [sum((-1)**(j-i)*comb(j,i)*f(i) for i in range(j+1)) for j in range(6)]


def main():
    data=read()
    targets=[Q(2**j,factorial(j)) for j in range(6)]
    print('targets',*targets)
    for f,val in ((lower,Q(1,9)),(upper,Q(1,5))):
        c=newton(f)
        assert sum(x*y for x,y in zip(c,targets))==val
        print(f.__name__,'binomial coefficients',*c,'at target',val)
    masses={0:Q(1,9),1:Q(2,5),3:Q(4,9),6:Q(2,45)}
    assert [sum(w*comb(x,j) for x,w in masses.items()) for j in range(6)]==targets
    print('matching lower law',*(f'{k}={m}' for k,m in masses.items()))
    for X in [500,1000,1500,2000,2500,3000,3500,4000,4500,5000]:
        E=[len(u|w) for p,(u,w) in data.items() if p<=X]
        n=len(E)
        total=[sum(comb(x,j) for x in E) for j in range(6)]
        low=sum(map(lower,E))
        high=sum(map(upper,E))
        assert low<=E.count(0)<=high
        print('X',X,'n',n,'good',E.count(0),'totals',*total[1:],
              'bounds on count',low,high)
    print('histogram',sorted(Counter(E).items()))
    print('moments',*[Q(t,n) for t in total[1:]])
    print('good primes',*[p for p,(u,w) in data.items() if not(u or w)])
    print('empty initial',sum(not u for u,w in data.values()),
          'empty multiplier',sum(not w for u,w in data.values()))
    print('union overlap',sum(len(u&w) for u,w in data.values()))
    density=prod(Q(2+len(u|w),p) for p,(u,w) in data.items())
    print('upper density below 10^-'+str(len(str(density.denominator//density.numerator))-1))


if __name__=='__main__':
    main()
