"""Certificate for structural and degenerate residues. Python 3.10+."""
from fractions import Fraction
from functools import cache
from math import factorial, prod
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pairnew.check import dual
from moving.check import B,K,red

# Clear each reversed coefficient by its factorial. Propagate a tangent, too.
facts = [factorial(i) for i in range(len(K))]


@cache
def values(m):
    z, d = [1], [0]
    for j in range(1,m):
        y = t = 0
        for i in range(j):
            c = K[j-i]*(facts[j-1]//facts[i])
            y += c*z[i]
            t += c*d[i]
        w = m-j
        z.append(2*w*w*(w+1)*y)
        d.append(2*w*(w+1)*(y+w*t))
    return tuple(sum(Fraction(a[m-i]*B[i],(i+1)*facts[m-i])
                     for i in range(1,m+1)) for a in (z,d))


def det(p,r):
    y = [0]
    for j in range(1,p+1):
        y.append((K[j]-sum(K[j-i]*2*(i+r)**2*(i+r+1)*pow(i,-1,p)*y[i]
                           for i in range(1,j))) % p)
    return y[p]


def sample(p,r,k,s,q,b):
    scale = Fraction(p**q*facts[q],s**q)
    return [scale*v for v in values(r+p*(k*q+b))]


primes = [p for p in range(11,98) if all(p%i for i in range(2,p))]
for p in primes:
    simple, paired, special = [], [], []
    for r in range(1,p-1):
        seed, direction = [red(v,p) for v in values(r)]
        if det(p,r):
            if not seed:
                assert direction
                simple.append((r,direction))
            continue
        d2,lam,mu = dual(p,r,K[1:])
        s = d2*r*r*(r+1)%p
        if seed and d2 and lam:
            paired.append((r,d2,lam))
        else:
            special.append((r,seed,d2,lam))
            assert (p,r,seed,d2,lam) in (
                (13,5,1,0,5), (19,8,0,16,6), (31,9,19,19,0))
    print(p,"simple seed",simple,"paired",paired,"special",special)

assert red(sample(13,5,3,6,1,2)[1],13) == 2
print("13,5 at q=1: derivative after division by 13 is 2")

pairs = [sample(19,8,2,1,q,0) for q in range(3)]
vals = [(red(x/19,19),red(y,19)) for x,y in pairs]
assert vals == [(15,2),(8,10),(15,18)]
assert red(values(27)[0],19) == 14
assert [q for q in range(19) if (7*(q-1)**2+8)%19==0] == [9,12]
assert all((2+8*q)%19 for q in [9,12])
print("19,8 even branch:",vals,"odd constant 14")

pairs = [sample(31,9,2,14,q,1) for q in range(3)]
vals = [(red(x,31),red(y,31)) for x,y in pairs]
assert vals == [(18,22),(25,19),(1,23)]
assert (18+7*24)%31 == 0 and (22-3*24+7*24*23//2)%31 == 22
print("31,9 odd branch:",vals,"derivative at q=24 is 22 after division by 31")
print("necessary divisor of m(m+1) for multiplicity >= 2:",prod(primes))
print("plus 11 divides m for multiplicity >= 3 by the layer theorem")
