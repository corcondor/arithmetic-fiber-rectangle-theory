"""Fixed-modulus limitations, using only integer arithmetic."""
from pathlib import Path
import sys
here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'fourth'))
from intervals import lie


def valuation(n,p):
    assert n
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v


def lower(m,p):
    n=m-1
    s=valuation(2*m*m*(m+1),p)
    base=valuation(m+1,p)+(2*n-1 if p==2 else 0)
    i=n
    while i>=p:
        i//=p
        base+=i
    return max(0,base-n//(p**s*(p-1)))


def demo():
    if not __debug__:raise RuntimeError('Enable assertions')
    primes=[p for p in range(2,160) if all(p%q for q in range(2,p))]
    print('m p guaranteed actual')
    for m,L,_ in lie(160):
        assert L
        for p in primes:
            v=valuation(L,p)
            assert v>=lower(m,p)
            if m in (77,83,142) and p in (2,11,13):
                print(m,p,lower(m,p),v)
    print(160*len(primes),'valuations checked')
    # Simultaneously impose p^100 for the first 37 primes.
    u=int((here.parent/'twelfth/root.txt').read_text().splitlines()[-1].split()[3])
    assert 0<=u<11**512 and u%11==3
    for case in ('m','m+1','alpha'):
        a=11**27
        m,period=(a*(1+11+11**3)-int(case=='m+1'),a*11**4)
        if case=='alpha':
            m,period=17+22*u,22*11**512
        for p in primes:
            if p in (2,11):continue
            r,d=(12,169) if p==13 else (0,p)
            m+=period*((r-m)*pow(period,-1,d)%d)
            period*=d
        for x in (m,m+period):
            assert (x+1)%169==13
            if case=='alpha':
                t=(x-17)//22
                assert x==17+22*t and (t-u)%11**512==0
            else:
                y=x+int(case=='m+1')
                assert valuation(y,11)==27 and (y//a)%11**4==1+11+11**3
            for p in primes:
                if p==11 and case=='alpha':
                    # nu_11((x-1)!)-t-nu_11(t!) >= floor((x-1)/11)-t-floor(t/10)
                    assert (x-1)//11-t-t//10>=100
                else:
                    assert lower(x,p)>=100
        print(case,'digits of first index',len(str(m)),'digits of period',len(str(period)),
              'each prime through 159 to power 100 OK')


if __name__=='__main__':demo()
