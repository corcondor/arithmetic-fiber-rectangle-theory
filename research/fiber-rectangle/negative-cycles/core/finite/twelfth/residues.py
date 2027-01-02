"""Use the original integer coefficient recursions. Python >=3.10."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'eleventh'),str(base/'fourth')]
from layers import kernel, U_series, f
from intervals import lie
from fractions import Fraction
from math import factorial


def check_tails():
    # Direct splitting at visited multiples, including jumps over a multiple.
    k,b=kernel(55)
    ex=[]
    for p in (5,11,13,17):
        for r in (1,2):
            m=r+2*p
            z=[Fraction(1)]
            for d in range(1,m):
                z.append(f(m-d)*sum(z[i]*k[d-i] for i in range(d))/d)
            t=sum(z[i]*b[m-i]/(m-i+1) for i in range(m))
            L=list(lie(m))[-1][1]
            assert t*4**(m-1)*factorial(m-1)*(m+1)==L
            a=old=0
            for j in range(3):
                offset=j*p
                y=[z[offset]]
                for d in range(m-offset):
                    if d:
                        y.append(Fraction(0) if d%p==0 else
                                 f(m-offset-d)*sum(y[i]*k[d-i] for i in range(d))/(offset+d))
                    tail=y[d]*b[m-offset-d]/(m-offset-d+1)
                    a+=tail
                    if d<p:
                        old+=tail
            assert a==t
            if old!=t:
                ex.append((p,r))
    assert len(ex)==8
    print("Visited-multiple paths vs direct sums and intervals: 8/8; shortened tails fail:",len(ex))


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    k,_=kernel(17*8)
    for p in (11,13,17):
        first=[]
        for m in range(1,p-1):
            a,_=U_series(m,k,p)
            j=next(i for i in range(1,(p+1)//2) if (a[i*p]-a[i])%p)
            first.append(j)
        assert max(first)<=3
        print('p',p,'s=0, least k for r=1..p-2:',*first)
    c,_=U_series(1,k,19)
    assert (c[19]-c[1])%19==5
    print('p=19, m=1: first discrepancy 5')
    check_tails()


if __name__=='__main__':
    main()
