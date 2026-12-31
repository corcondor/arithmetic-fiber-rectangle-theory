"""Twelve shifts in a full period and the two isolated residues.
Python 3.10+, python-flint 0.9.0. Assertions must be enabled.
"""
from flint import fmpz
from sieve import P, bit

def value(a):
    w,v=[0,1],[0,1]
    for i in range(2,a+1):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1,i)))
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1,i+1)))
    def deriv(g):
        return [sum(j*g[j]*w[i+1-j] for j in range(1,i+1)) for i in range(a+1)]
    sq=[sum(w[j]*w[i-j] for j in range(1,i)) for i in range(a+2)]
    K=[0]+[sum(sq[j]*w[i+2-j] for j in range(2,i+2)) for i in range(1,a+1)]
    h=deriv(deriv(v))
    for n in range(1,a):
        h=[(j-n)*h[j]+2*(j+1)*sum(i*i*K[j-i]*h[i] for i in range(1,j))
           for j in range(a+1)]
    return 4**(a-1)*h[a]

def find(a,extra):
    signs={}
    for p,A in P.items():
        if a%p not in A:
            poss={bit(r-a,p) for r in A}
            if len(poss)==1: signs[p]=poss.pop()
    small=[q for q in [2,3,5,7,*P] if q<3000 and q not in signs]
    other=[q for q in extra if q not in small and q not in signs]
    cols=other+small
    basis={}
    for p,sign in signs.items():
        row=sum(bit(q,p)<<i for i,q in enumerate(cols))+(sign<<len(cols))
        witness={p}
        while row:
            pivot=(row&-row).bit_length()-1
            if pivot not in basis:
                basis[pivot]=(row,witness)
                break
            v,w=basis[pivot]
            row^=v
            witness^=w
    i=max(i for i,(v,_) in basis.items() if v>>len(cols))
    assert i>=len(other)
    W=basis[i][1]
    assert all(all((r-a)%v and bit(r-a,v)==signs[v] for r in P[v]) for v in signs)
    assert sum(signs[v] for v in W)%2
    assert all(sum(bit(q,v) for v in W)%2==0 for q in cols[:i])
    threshold=cols[i] if i<len(cols) else 3000
    print("anchor",a,"threshold",threshold,"witness size",len(W))
    print(" ".join(map(str,sorted(W))))
    return threshold

for a in [*range(1,14),29]:
    v=abs(value(a))
    assert v
    if a==29:
        extra=[2,3,5,7,332669425250293649939552338063,
               6662314632824518138561587077650755154037]
    else:
        extra=[int(q) for q,e in fmpz(v).factor()]
    assert all(fmpz(q).is_prime() and v%q==0 for q in extra)
    for q in extra:
        while v%q==0:
            v//=q
    assert v==1
    print("seed primes",extra)
    assert find(a,extra)>1500
