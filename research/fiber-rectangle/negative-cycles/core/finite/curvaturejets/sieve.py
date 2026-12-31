"""Exact orbit bounds from the three existing prime tables, Python 3.10+."""
from fractions import Fraction
from math import prod, isqrt, lcm
from pathlib import Path
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Enable assertions")

base = Path(__file__).resolve().parents[1]
def load_rows():
    rows = {}
    for name in ["sixth/spectrum.txt", "seventh/primes.txt", "eighth/primes.txt"]:
        for line in (base/name).read_text().splitlines():
            left,right = line.split("|")
            p,_,_,_,*u = map(int, left.split())
            w = list(map(int,right.split()))
            assert p not in rows and all(1 <= a <= p-2 for a in u+w)
            rows[p] = {0,p-1,*u,*w}
    assert list(rows)==[p for p in range(5,10001)
                        if all(p%i for i in range(2,isqrt(p)+1))]
    return {p:rows[p] for p in rows if p>7}

P=load_rows()
assert P[59]=={0,58} and pow(7,29,59)==1
factors=defaultdict(list)
orders=[]
for p in P:
    n=p-1
    order=n
    for q in range(2,isqrt(p-1)+2):
        if n%q: continue
        power=1
        while n%q==0:
            n//=q
            power*=q
            if order%q==0 and pow(7,order//q,p)==1:
                order//=q
        factors[q].append(power)
    if n>1:
        factors[n].append(n)
        if pow(7,order//n,p)==1: order//=n
    assert pow(7,order,p)==1
    orders.append(order)

def exponent(f):
    assert 0 < f < 1
    n=0
    while f*10<1:
        f*=10
        n+=1
    assert f<1
    return n

quotients=sorted([Fraction(p,len(v)) for p,v in P.items()],reverse=True)
if __name__ == "__main__":
    print("prime count",len(P),"good",sum(len(v)==2 for v in P.values()))
    for d in [1,2,10,50,100]:
        size=prod(prod(sorted(v,reverse=True)[:d]) for v in factors.values())
        bound=4*size/prod(quotients[d-1:])
        print("generators",d,"joint exceptional fraction < 10^-",exponent(bound))
    one=4*lcm(*orders)/prod(quotients)
    print("base 7 alone, using its order, exponent",exponent(one))
    print("59 has exactly the two structural residues, 7 is a square there")

# Force an odd exponent outside the small primes in m-a.
def bit(n,p):
    assert n%p
    return int(pow(n,(p-1)//2,p)!=1)

def certificate(a,cutoff):
    signs={}
    for p,A in P.items():
        if a%p in A:
            continue
        allowed={bit(r-a,p) for r in A}
        if len(allowed)==1:
            signs[p]=allowed.pop()
    small=[q for q in [2,3,5,7,*P] if q<cutoff and q not in signs]
    basis={}
    for p,sign in signs.items():
        row=sum(bit(q,p)<<i for i,q in enumerate(small))+(sign<<len(small))
        witness={p}
        while row:
            pivot=(row&-row).bit_length()-1
            if pivot==len(small):
                # Verify the certificate directly without using the basis.
                assert all(all((r-a)%v for r in P[v]) for v in signs)
                assert all(all(bit(r-a,v)==signs[v] for r in P[v]) for v in witness)
                assert sum(signs[v] for v in witness)%2
                assert all(sum(bit(q,v) for v in witness)%2==0 for q in small)
                print("shift",a,"odd exponent at a prime >=",cutoff,
                      "witness size",len(witness))
                print(" ".join(map(str,sorted(witness))))
                return
            if pivot not in basis:
                basis[pivot]=(row,witness)
                break
            v,w=basis[pivot]
            row^=v
            witness^=w
    raise AssertionError(a)

if __name__ == "__main__":
  for a,cutoff in [(1,1873),(2,1861),(13,1637),(29,1597)]:
    certificate(a,cutoff)
