"""Finite certificates of infinite congruence families for the b=5 cut.

Run python -B congruences.py. Pure Python, integer arithmetic.
For each prime q, lists of length q^2 denote sequences extended from index
q onward by period q(q-1). They are closed under shift, multiplication by
the index, and binomial convolution over F_q (proof in the note).
"""
from fractions import Fraction
from math import isqrt
from operator import mul
import sys


def prove(q):
    """Return the certified infinite residue classes."""
    assert q>=5 and all(q%i for i in range(2,isqrt(q)+1))
    d=q*q
    # Construct the candidate sequence G_j=g_{j+1} and check its defining
    # equation D G=-2(X+2)(4 V_2*G - 3 V_1*V_1), V_i=(X+1)^i G.
    # For the shift at the last coordinate use G[d]=G[q].
    G=[1]
    rows=[]
    pascal=[1]
    for t in range(d):
        row=[(j,c*G[t-j]%q,(t-j+1)**2%q) for j,c in enumerate(pascal)
             if c and G[t-j]]
        rows.append(row)
        rhs=-2*(t+2)*sum(c*G[j]*(4*w-3*(j+1)*(t-j+1)) for j,c,w in row)%q
        if t==d-1:
            assert G[q]==rhs, ('grid fails closure',q)
        else:
            G.append(rhs)
        pascal=[1]+[(x+y)%q for x,y in zip(pascal,pascal[1:])]+[1]

    # Each row H_n then belongs to the same finite algebra. A repeated full
    # state (n mod q, H_n) proves periodicity, including every future H_n[0].
    H=tuple((j+1)**4*G[j]%q for j in range(d))
    seen={}
    values=[None]
    # The following storage is only for speed, not part of the certificate.
    matrices={}
    n=1
    while (n%q,H) not in seen:
        assert n<=2*d+q, ('no short cycle found',q)
        seen[n%q,H]=n
        values.append(H[0])
        if n%q not in matrices:
            A=[]
            for t,row in enumerate(rows):
                base=2*(t+n+1)**2
                a=[0]*d
                for j,c,w in row:
                    a[j]=4*c*(n+j)*(base-w)%q
                u=t+1 if t+1<d else q
                a[u]+=1
                A.append(bytes(a[:max(t+1,u+1)]))
            matrices[n%q]=A
        H=tuple(sum(map(mul,a,H))%q for a in matrices[n%q])
        n+=1
    start=seen[n%q,H]
    period=n-start
    assert period%q==0
    # Pick only classes with no zero even in the preperiod.
    missing=sorted({i%q for i in range(2,n) if values[i]==0})
    certified=sorted(set(range(q))-set(missing))
    return start,period,certified,missing


def main(primes):
    uncovered=Fraction(1)
    assert len(set(primes))==len(primes)
    for q in primes:
        start,period,good,bad=prove(q)
        if q==7: assert (start,period,good)==(8,42,[2,3,4,5])
        uncovered*=Fraction(len(bad),q)
        print('q =',q,'dimension',q*q,'cycle start',start,'period',period)
        print('nonzero for all r >= 2 with r mod q in',good)
        print('complement',bad)
        print('cumulative lower density',1-uncovered,f'({float(1-uncovered)*100:.10f}%)',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main(tuple(map(int,sys.argv[1:])) or (5,7,11,13,17,19,23))
