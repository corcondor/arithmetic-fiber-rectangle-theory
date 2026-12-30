"""Character matrices for m, m+1 and the 513 truncated exceptional roots."""
import sys
from math import gcd
from functools import lru_cache
import numpy as np
from scan import read,here


def permitted(e):
    data,sec=read()
    data[14407]=set(),set()  # good prime from ../eleventh/sieve.py full
    return {p:u|{r for r in w if r%2!=e or p<11 or not sec[p,r]}
            for p,(u,w) in data.items()}


@lru_cache(None)
def chars(p,d):
    assert (p-1)%d==0 and d in (2,3,4,5)
    g=next(pow(z,(p-1)//d,p) for z in range(2,p)
           if pow(z,(p-1)//(2 if d==4 else d),p)!=1)
    v={pow(g,i,p):i for i in range(d)}
    assert len(v)==d
    return v


def character(x,p,d):
    return chars(p,d)[pow(x,(p-1)//d,p)]


def rank(A,p):
    M=np.array(A,dtype=np.int16)%p
    a=0
    for j in range(M.shape[1]):
        I=np.flatnonzero(M[a:,j])
        if not len(I):continue
        i=a+int(I[0])
        M[[a,i]]=M[[i,a]]
        M[a]=M[a]*pow(int(M[a,j]),-1,p)%p
        M[a+1:]=(M[a+1:]-M[a+1:,j:j+1]*M[a])%p
        a+=1
    print('rows',len(A),'columns',len(A[0]),'rank',a)
    assert a==len(A[0])


def power_test(e,C):
    def support(B,shift):
        return [p for p in [2,3]+list(C) if p<=B and (p!=2 or shift==e)]
    def is_power(x,p,k):
        return pow(x,(p-1)//gcd(k,p-1),p)==1
    P=support(2609,0)
    A=[[character(x,q,2) for x in P]+[character(-1,q,2)]
       for q,S in C.items() if q>2609 and
       all(character(r,q,2)==character(-1,q,2) for r in S)]
    print('parity',e,'m',end=' ')
    rank(A,2)
    for N,d,B in [(1,2,2707),(2,4,1129),(4,3,1129),(12,5,1129)]:
        P=support(B,1)
        A=[[character(x,q,d) for x in P] for q,S in C.items()
           if q>B and (q-1)%d==0 and all(not is_power(r+1,q,N)
                      or is_power(r+1,q,d) for r in S)]
        print('parity',e,'m+1',N,d,end=' ')
        rank(A,2 if d==4 else d)


def factors(n,trial):
    assert 0<n<11**10
    for p in trial:
        if p*p>n:break
        if n%p:continue
        while n%p==0:n//=p
        yield p
    if n>1:yield n


def sieve(n):
    a=bytearray([1])*(n+1)
    for p in range(2,n+1):
        if not a[p]:continue
        yield p
        for i in range(p*p,n+1,p):
            a[i]=0


def tails(C,limit):
    digits,u,a,M=map(int,(here.parent/'twelfth/root.txt').read_text().splitlines()[-1].split()[1::2])
    assert digits==512 and 0<=u<11**512 and M==22*11**512 and a==17+22*u
    allp=list(sieve(11**5))
    P=[p for p in allp if p<=limit]
    R={}
    for q,S in C.items():
        if q<=limit:continue
        sq=bytearray(q)
        for i in range(1,q):
            sq[i*i%q]=1
        row=sum((1-sq[p])<<j for j,p in enumerate(P))
        R[q]=(row,sq,sorted(S|{0,-1}))
    roots=[u%11**b for b in range(513)]
    ranks=[]
    for b,v in enumerate(roots):
        if b<512 and roots[b+1]==v:continue
        # Last occurrence reaches the largest number of distinct later prefixes.
        extra=set()
        for w in roots[b+1:b+11]:
            if w!=v:
                diff=w-v
                assert diff%11**b==0
                extra.update(factors(diff//11**b,allp))
        extra=sorted(p for p in extra if p>limit)
        shift=17+22*v
        basis={}
        for q,(row,sq,V) in R.items():
            if q in extra:continue
            s=shift%q
            Y=[(i-s)%q for i in V]
            if 0 in Y:continue
            z=1-sq[Y[0]]
            if any(sq[i]==z for i in Y[1:]):continue
            x=row+sum((1-sq[p%q])<<(len(P)+i) for i,p in enumerate(extra))
            while x:
                i=x.bit_length()-1
                if i not in basis:
                    basis[i]=(x,z)
                    break
                w,j=basis[i]
                x^=w
                z^=j
            else:
                if z:break
        else:
            raise ValueError((b,limit,extra))
        ranks.append(len(basis))
    assert len(ranks)==len(set(roots))==469
    print('prefixes',len(roots),'distinct',len(ranks),'cutoff',limit,
          'pivots before obstruction',min(ranks),max(ranks))
    print('first block of eleven distinct prefixes starts at',
          next(b for b in range(503) if len(set(roots[b:b+11]))==11))


if __name__=='__main__':
    if not __debug__:sys.exit('Enable assertions')
    for parity in (0,1):
        power_test(parity,permitted(parity))
    tails(permitted(1),1100)
