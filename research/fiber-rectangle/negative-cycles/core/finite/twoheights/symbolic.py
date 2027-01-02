"""Check two degrees against the full first variation in two variables."""
from pathlib import Path
import sys
from math import prod
sys.path.append(str(Path(__file__).resolve().parents[1] / 'onebracket'))
from marked import sym, observed, ux, val
from rational import calc
from finite import P,second

def run(D,E,rmax):
    F=E
    drop=0
    for r in range(2,rmax+1):
        F=(D,F)
        f,J=sym(F)
        k=r-1
        pc=prod(n**D-1 for n in range(2,k+3))
        c,d=calc(k,D,E)
        top=int(observed(J,k)(1,0))
        assert top==c
        # q=y+4 at s=1. Convert from y to the absolute exponent.
        nextq=int(observed(J,k-1)(1,0))-4*k*top
        # dV is -(q+M)J+(rq-2M)f at n=2.
        M=k*D+E+2*k
        behind=nextq+M*top-(r*f if r==2 else 0)
        assert (behind-second(k,D,E)*pc)%P==0
        if not c:
            drop+=1
            assert nextq==d
    print('D E rmax drops',D,E,rmax,drop)
    for f in (val,ux):
        f.cache_clear()
    return drop

if __name__=='__main__':
    checks=[(2,4,10),(2,8,9),(4,2,8),(4,6,8),(4,8,9),
            (4,12,10),(6,4,7),(6,12,9),(8,6,7),(8,16,10)]
    n=sum(run(*p) for p in checks)
    print('two-coefficient checks, including drops',sum(p[-1]-1 for p in checks),n)
