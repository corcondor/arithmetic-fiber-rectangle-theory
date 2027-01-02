"""Check the marked partition equations, with exact integers and no period data."""
from collections import Counter
from itertools import product
from math import lcm


def words(d):
    if not d:
        yield (0,)
        return
    for w in words(d-1):
        for j in range(max(w)+2):
            yield w+(j,)


def name(x):
    h = {}
    return tuple(h.setdefault(t,len(h)) for t in x)


def direct(pi, n):
    # Occurrence zero is the marker. Its root is prescribed in all lifts.
    return Counter(name(zip(pi,(0,)+s)) for s in product(range(n),repeat=len(pi)-1))


def weight(pi, rho):
    parent = {}
    for a,b in zip(pi,rho):
        if parent.setdefault(b,a) != a:
            return ()
    hist = Counter(parent.values())
    # coefficients of the product, removing X from the marked block
    v = [1]
    for k,h in hist.items():
        for j in range(int(k==0),h):
            v = [a-j*b for a,b in zip([0]+v,v+[0])]
    return tuple(v)


def eval_poly(v,x):
    y = 0
    for c in v[::-1]:
        y = x*y+c
    return y


def test(d):
    group = list(words(d))
    assert len(set(group))==len(group)
    group.sort(key=max)
    U = {pi:{rho:weight(pi,rho) for rho in group if weight(pi,rho)} for pi in group}
    assert all(max(pi)==len(set(pi))-1 for pi in group)
    for pi,row in U.items():
        assert row[pi] == (0,)*max(pi)+(1,)
        for n in ([2,3] if d<=4 else [2]):
            assert direct(pi,n)==Counter({rho:eval_poly(v,n) for rho,v in row.items()})
        # Polynomial identity D_X U = U diag(X^j), coefficient by coefficient.
        accum = {rho:[0]*(d+1) for rho in row}
        for mid,coeff in row.items():
            for rho in U[mid]:
                for j,x in enumerate(coeff):
                    accum[rho][j] += x
        for rho,lst in accum.items():
            assert lst==[int(i==max(rho)) for i in range(d+1)]

    # Test both the restricted z=0 recovery and a positive number of zeros.
    for z in (0,1,6,11):
        M = lcm(*(2**(z+j)-1 for j in range(int(z==0),d+1)))
        if M<=1:
            continue
        tv = {x:(-1)**i*(10*i+27) for i,x in enumerate(group) if z or max(x)}
        def defect(N):
            return {x:N**z*sum(eval_poly(v,N)*tv[y] for y,v in row.items())-tv[x]
                    for x,row in U.items() if x in tv}
        A,B = defect(2),defect(M)
        for pi in tv:
            got = sum(c*(M**(z+j)//(2**(z+j)-1)*A[rho]-B[rho])
                      for rho,v in U[pi].items() for j,c in enumerate(v) if c and z+j)
            assert got==tv[pi]

    print(d,len(group),sum(map(len,U.values())),[sum(max(x)==j for x in group) for j in range(d+1)])


if __name__=='__main__':
    print('d patterns comparable_pairs projector_ranks')
    for d in range(6):
        test(d)
    # Count the modular kernel of the actual 5 by 5 matrix in a direct enumeration.
    group = list(words(2))
    for n,mod in ((2,2),(2,3),(2,9),(3,3)):
        rows = [[n**6*direct(x,n)[y]-int(x==y) for y in group] for x in group]
        size = sum(all(not sum(a*b for a,b in zip(r,v))%mod for r in rows)
                   for v in product(range(mod),repeat=5))
        assert size=={(2,2):1,(2,3):9,(2,9):27,(3,3):1}[n,mod]
        print('zeta(5,3) power',n,'modulus',mod,'kernel',size)
    print('All partition checks passed.')
