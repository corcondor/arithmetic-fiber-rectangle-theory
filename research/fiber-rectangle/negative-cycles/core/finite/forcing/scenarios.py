"""Two quadratic divisors occur for p=5 mod 6.
At 227 use the loose independent bounds of the proof including the merged pole.
The full-profile solution is always in the box.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"orbittrace"))
from sympy import primerange
from build import run
from profiles import aggregate, possibilities, patterns as regular, tests


def added(p,N):
    # Negative of the contributions above both signs of a root of Q
    w=[x for x in range(p) if (625*(x-1)**2+266)%p==0]
    yield (0,0),(0,)*(N-1)
    def at(x):
        return tuple((2*(k+5-x*pow(x-1,-1,p))*pow(x,k-1,p))%p for k in range(2,N+1))
    if w:
        assert len(w)==2
        for a in range(2):yield (1-a,a),at(w[a])
    # traces T_j of powers of the roots; sum z^k/(z-1)=T_{k-1}+...+T_0
    tr=[2,2]
    for j in range(2,N):
        tr.append((2*tr[-1]-891*pow(625,-1,p)*tr[-2])%p)
    yield (1,1),tuple((2*(k+5)*tr[k-1]-2*sum(tr[:k]))%p for k in range(2,N+1))

def patterns(p,N):
    for pair,a in regular(p,N):
        for bins,b in added(p,N):
            yield pair+bins,tuple((x+y)%p for x,y in zip(a,b))


if __name__=="__main__":
    primes=[p for p in primerange(13,258) if p%6==5]
    z=iter(run("moments",(row for p in primes for row in tests(p))))
    print("p orbits counts after T4, then T6, ..., stopping at uniqueness")
    for p in primes:
        a=aggregate(p,z)
        c=possibilities(p,a,patterns)
        assert c[-1]==1
        print(p,len(a),*c,flush=True)
    assert next(z,None) is None
