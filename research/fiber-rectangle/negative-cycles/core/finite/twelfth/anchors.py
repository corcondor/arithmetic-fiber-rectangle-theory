"""Quadratic character obstructions to zero indices. Python 3.10+."""
from math import gcd, isqrt
from pathlib import Path
from ast import literal_eval
import os, sys

here=Path(__file__).resolve().parent
base=here.parent
sys.path[:0]=[str(base/'fourth'), str(base/'eighth')]
from intervals import lie
import bounds


def verified_primes():
    prime={p for p in range(2,98) if all(p%t for t in range(2,isqrt(p)+1))}
    for line in (here/'Pock.txt').read_text().splitlines():
        n,g,*qs=map(int,line.split())
        assert n>97 and pow(g,n-1,n)==1
        f=n-1
        for q in qs:
            assert q in prime and f%q==0
            assert gcd(n,pow(g,(n-1)//q,n)-1)==1
            while f%q==0:
                f//=q
        assert ((n-1)//f)**2>n
        prime.add(n)
    return prime


def chi(p,a):
    u=pow(a,(p-1)//2,p)
    assert u in (1,p-1)
    return int(u!=1)


def certificate(r,S,good):
    # Eliminate equations over F_2, carrying the combination giving each row.
    rows={}
    for p in good:
        if p in S or p<=r+1 or chi(p,-r)!=chi(p,-r-1):
            continue
        row=sum(chi(p,x)<<k for k,x in enumerate(S))
        b=chi(p,-r)
        used={p}
        while row:
            j=row.bit_length()-1
            if j not in rows:
                rows[j]=(row,b,used)
                break
            a,t,A=rows[j]
            row^=a
            b^=t
            used=used.symmetric_difference(A)
        if row==0 and b:
            assert all(sum(chi(q,x) for q in used)%2==0 for x in S)
            assert sum(chi(q,-r) for q in used)%2==1
            return sorted(used)
    raise ValueError(r)


def main():
    prime=verified_primes()
    directory=Path.cwd()
    try:
        os.chdir(base/'eighth')
        data=bounds.read()
    finally:
        os.chdir(directory)
    good=sorted(p for p,(u,w) in data.items() if not u and not w)
    L={r:v for r,v,_ in lie(24)}
    parts=(here/'anchorparts.txt').read_text().splitlines()
    assert len(parts)==24 and len(data)==1227
    assert set(data)=={p for p in range(5,10001)
                      if all(p%i for i in range(2,isqrt(p)+1))}
    print('r  size of S  good primes in quadratic character certificate')
    for r,line in enumerate(parts,1):
        idx,terms=line.split(maxsplit=1)
        assert int(idx)==r
        S=set(literal_eval(terms))
        B=210*r*(r+1)*abs(L[r])
        for x in S:
            assert x in prime and B%x==0
            while B%x==0:
                B//=x
        assert B==1
        S.update(p for p,(u,w) in data.items() if r%p in u or r%p in w or r%p in (0,p-1))
        used=certificate(r,sorted(S),good)
        print(r,len(S),*used)
    print('k, common modulus, distinct necessary primes for every zero')
    for k,c in [(1,1),(2,2),(3,6),(4,12)]:
        assert all(c%i==0 for i in range(1,k+1))
        assert all(sum(r%c==b for r in L)==24//c for b in range(c))
        print(k,c,24//c)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
