"""Mixed differences from independent negative triangles, with p-adic tests."""
from itertools import product, combinations
from math import prod, comb
from fractions import Fraction
from collections import Counter
if not __debug__:
    raise RuntimeError("Assertions required")

def triangles(e):
    cols = [v for v in product((-1,1),repeat=2) if prod(v)==e]+[(-1,-1)]
    def edge(i,j):
        return -1 if j<2 else 1 if i>=2 else cols[j-2][i]
    return Counter(int(prod(edge(i,j) for i,j in combinations(w,2))<0)
                   for w in combinations(range(5),3))

pl,mi=triangles(1),triangles(-1)
mu=[pl[i]-mi[i] for i in (0,1)]
assert mu==[-2,2]
print("supports [positive,negative]",[pl[i] for i in (0,1)],[mi[i] for i in (0,1)])
def mixed(dmax):
    w=[1]
    for d in range(dmax+1):
        assert w==[(-1)**(d-i)*2**d*comb(d,i) for i in range(d+1)]
        yield w
        v=[0]*(len(w)+1)
        for i,c in enumerate(w):
            for j,a in enumerate(mu):
                v[i+j]+=c*a
        w=v
def integral(w,F):
    return sum(c*F(i) for i,c in enumerate(w))
def mod(x,t):
    return x.numerator*pow(x.denominator,-1,t)%t

# Earlier j=3 polynomial. This does not posit a j=5 example.
def P(x):
    return 276+96*x+421*comb(x,2)
rec=[integral(w,P)//(2**d) for d,w in enumerate(mixed(4))]
assert rec==[276,96,421,0,0]
assert [x for x in range(509) if P(x)%509==0]==[293,358]
print("Newton coefficients",rec)
for p,h in [(7,5),(17,3),(23,4)]:
    for b in range(1,5):
        x=Fraction(-b,5)
        def F(i):
            return Fraction(1,1-p*i)
        total=0
        coeff=Fraction(1)
        t=p**h
        for d,w in enumerate(mixed(p*h+2)):
            if d:
                coeff*=(x-d+1)/d
            Hd=integral(w,F)
            term=mod(coeff*Hd/2**d,t)
            if d>=p*h:
                assert term==0 and mod(Hd,t)==0
            else:
                total+=term
        assert total%t==mod(F(x),t)
    print("p,h",p,h,"all four shifts PASS")
