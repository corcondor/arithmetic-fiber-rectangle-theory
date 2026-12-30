"""Mixed coefficient via rational interpolation on positive charge directions."""
from itertools import permutations
from functools import cache
from math import factorial
import chambers as c
from decimal import Decimal as D

def logged(weights,h):
    perms=set(permutations(weights))
    f=sum(c.ordered(w,2) for w in sorted(perms))/len(perms)
    # reflection removes all odd powers after averaging over permutations.
    assert max(abs(v) for (i,j),v in f.items() if i<=2 and j<=h+2 and j%2)<D('1e-26')
    x=c.P((k,v) for k,v in f.items() if k[0]<=2 and 0<k[1]<=h+2 and k[1]%2==0)
    return sum((-1)**(i-1)*x**i/i for i in range(1,h//2+2))

def extract(top=6):
    # mixed z^h w^2 coefficient. Set w=lambda*z. Extract [k l] from
    # logarithms for k,l in {(1,1),(2,1),(1,2)} after mixed projection.
    if top+2>c.H: raise ValueError('raise c.H before the first transform')
    nodes=range(1,top+4)
    parts={}
    for j in nodes:
        parts[j]=3*logged((1,j),top)-(logged((1,1,j),top)+logged((1,j,j),top))/2
    ell={}
    for h in range(2,top+1,2):
        out=c.P()
        xs=range(1,h+4)
        for i in xs:
            p=c.unit
            for j in xs:
                if j!=i:p=p*(c.z-j)/(i-j)
            out+=parts[i]*p[0,2]
        k=4*(c.single(h)+h//2*c.single(h+1)-(h//2+1)*c.single(h+2))
        assert abs(out[1,h+2]-k)<D('1e-24')
        ell[h]=out[2,h+2]
    return ell

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    for h,x in extract().items():print(h,f'{x:.28f}')

