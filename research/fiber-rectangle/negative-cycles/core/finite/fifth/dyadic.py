"""Exact EGF and path checks for dyadic.md. Python standard library."""
from math import comb
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from intervals import lie

def v(x):
    assert x
    return (x & -x).bit_length()-1

def triangular(N):
    # T=z+T^2 T'/2 -T D_z(T T'). S=T^2/2, R=TT'=S'.
    T,S=[0,1],[0,0]
    for n in range(2,N+1):
        c=sum(comb(n,i)*T[i]*T[n-i] for i in range(1,n))
        assert c%2==0
        S.append(c//2)
        a=sum(comb(n,i)*S[i]*T[n-i+1] for i in range(2,n+1))
        b=sum(comb(n,i)*T[i]*(n-i)*S[n-i+1] for i in range(1,n))
        T.append(a-b)
    tau=[sum(comb(n,i)*S[i]*T[n-i] for i in range(n+1)) for n in range(N+1)]
    for n in range(1,N+1):
        assert T[n]%4==(1 if n%4 in (0,1) else 3)
        if n>=3:
            assert tau[n]%4==(2*T[n]+n*T[n-1])%4
    b=T[:]
    for _ in range(3):
        b=[sum(comb(n,i)*T[i]*b[n-i+1] for i in range(1,n+1)) for n in range(N+1)]
    assert all(x%2 for x in b[1:])
    for n in range(1,N):
        w=[Fraction(0)]*n+[Fraction(1)]
        for i in range(n-1,0,-1):
            w[i]=sum(w[j]*2*i*comb(j+1,i-1)*tau[j-i+2] for j in range(i+1,n+1))/(n-i)
        yield n,sum(t*y for t,y in zip(w,b))*8**(n-1)/n

def main():
    h={n:x for n,x,_ in lie(256)}
    clean=[]
    for line in Path(__file__).with_name('classes.txt').read_text().splitlines():
        p,*bad=map(int,line.split())
        if bad==[0,p-1]:
            clean.append(p)
        if 2*p-1<=256:
            assert bad==[0]+[i for i in range(1,p) if h[p+i]%p==0]
    assert len(clean)==32
    print('Only two remaining classes for',len(clean),'primes:',*clean)
    print('C++ exclusions agree with the integer recurrence through p=127.')
    for i,x in triangular(65):
        assert x==h[i]
    print('Triangular eigenvector and interval recurrence agree through 64.')
    groups=[[],[],[]]
    for n,x in h.items():
        a,t=v(n+1),v(n)
        checks=(n<2**(2*t+2),a>=2 and n+1==2**a,a>=2 and n+1==3*2**a)
        for g,c in zip(groups,checks):
            if c:
                assert v(x)==3*n-3-t
                g.append(n)
    for g in groups:
        print('verified',len(g),'depths:',*g)
    assert v(h[9])==26
    print('Outside the range, n=9 gives',v(h[9]),'instead of',3*9-3)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    main()
