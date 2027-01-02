"""Parity witnesses, computed without the prime-distribution conjecture."""
from pathlib import Path
import os
import sys
from itertools import combinations
from fields41 import reduced_forms, chi
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'eighth'))
import bounds


def load():
    old=Path.cwd()
    try:
        os.chdir(here.parent/'eighth')
        data=bounds.read()
    finally:
        os.chdir(old)
    return data


def bit(x,q):
    t=pow(x,q//2,q)
    assert t in (1,q-1)
    return int(t!=1)


def rank(v):
    piv={}
    for x in v:
        while x:
            k=x.bit_length()
            if k in piv:x ^= piv[k]
            else:
                piv[k]=x
                break
    return len(piv)


def main():
    if not __debug__:raise ValueError("Enable assertions")
    data=load()
    good=[q for q,(u,w) in data.items() if not u and not w]
    Q=[q for q in good if not bit(2,q) and not bit(3,q)]
    assert len(Q)==32 and {167,193,311}.issubset(Q)
    print('good primes, selected primes',len(good),len(Q))
    print('coordinates',*Q)
    def vec(n):
        return sum(bit(n,q)<<i for i,q in enumerate(Q))
    for x in (-1,2,3,5,7,11,41):
        print(x,format(vec(x),'032b')[::-1])
    for i in range(1,5):assert vec(-i)==vec(-1)
    for r in (1,2,3):
        hits=[p for p,(u,w) in data.items() if r in u|w]
        assert hits=={1:[7,9043],2:[443],3:[5,43,349,619]}[r]
        assert all(r not in data[p][0] for p in hits)
        print('first discrepancy zero in 5..10000, r',r,*hits)
    assert [chi(p) for p in (2,3,5,7,43,349,443,619,9043)]==[1,1,1,1,-1,1,1,1,1]
    assert rank([vec(-1),vec(5),vec(7),vec(11),vec(41)])==5
    for s in ((7,),(),(5,),(5,7)):
        A=[vec(-1)]+list(map(vec,s))
        n=rank(A)
        assert n==len(A)
        print('exceptional primes',s,'rank',n,'characters',2**(len(Q)-n))
    for s in ((5,7),(5,7,9043,443),(5,7,9043,443,349,619)):
        def passes(pair):
            def sign(z):return sum(bit(z,q) for q in pair)%2
            return sign(-1) and not any(sign(z) for z in s)
        one=[q for q in Q if passes((q,))]
        two=sorted(a*b for a,b in combinations(Q,2) if passes((a,b)))
        print('annihilate',s,'single',one,'pairs',len(two),'first three',two[:3])
    for D in (-167,-311,-32231):
        print('D class number signs at 11,41',D,len(list(reduced_forms(D))),
              *(1-2*bit(D,q) for q in (11,41)))
    assert bit(-1,167) and not bit(7,167)
    assert bit(-1,311) and not bit(5,311) and not bit(7,311)


if __name__=='__main__':main()
