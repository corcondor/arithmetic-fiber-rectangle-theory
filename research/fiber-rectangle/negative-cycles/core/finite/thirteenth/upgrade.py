"""Upgrade the earlier 24 prime witnesses. Python >=3.10."""
from scan import here,read
import sys
sys.path.insert(0,str(here.parent/'twelfth'))
import anchors
from ast import literal_eval


def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    data,_=read()
    good=sorted(p for p,(u,w) in data.items() if not u and not w)
    table=[list(map(int,x.split())) for x in (here/'anchors32.txt').read_text().splitlines()]
    rows=(here.parent/'twelfth/anchorparts.txt').read_text().splitlines()
    prime=anchors.verified_primes()
    L={r:v for r,v,_ in anchors.lie(24)}
    print('r, number of excluded primes, primes in product of quadratic characters')
    for r,line in enumerate(rows,1):
        idx,terms=line.split(maxsplit=1)
        assert int(idx)==r
        S=set(literal_eval(terms))
        v=210*r*(r+1)*abs(L[r])
        for p in S:
            assert p in prime and v%p==0
            while v%p==0:v//=p
        assert v==1
        S.update(p for p,(u,w) in data.items() if r%p in u|w|{0,p-1})
        S.update(p for p,*hits in table if r in hits)
        J=anchors.certificate(r,sorted(S),good)
        print(r,len(S),*J)


if __name__=='__main__':main()
