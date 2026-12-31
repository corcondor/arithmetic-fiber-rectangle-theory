"""Negative Hamilton cycles on each vertex support, and a triangular inversion."""
from itertools import product, permutations, combinations
from math import comb, factorial, prod, lcm
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'classarith'))
from direct_311 import original
if not __debug__:raise RuntimeError('Run with assertions')
def K(d,l):
    n=2*d
    return sum((-1)**t*comb(n,t)*comb(factorial(n-2)*(comb(t,2)+comb(n-t,2)),l)
               for t in range(n+1))
def exact(d,sgn):
    n=2*d
    C=[v for v in product((-1,1),repeat=n) if prod(v)==sgn]+[(-1,)*n]
    def sign(i,j):
        i,j=sorted((i,j))
        if j<n:return -1
        return C[j-n][i] if i<n else 1
    S=[]
    for W in combinations(range(n+len(C)),n+1):
        ctr=0
        for L in permutations(W[1:]):
            if L[0]>L[-1]:continue
            R=(W[0],)+L+(W[0],)
            ctr+=prod(sign(i,j) for i,j in zip(R,R[1:]))<0
        S.append(ctr)
    return S
for d in range(1,5):
    assert all(K(d,l)==0 for l in range(d))
    assert K(d,d)*factorial(d)==factorial(2*d)*factorial(2*d-2)**d
    print('row',d,[K(d,l) for l in range(1,5)])
graphs={d:(exact(d,1),exact(d,-1)) for d in (1,2)}
for d,(plus,minus) in graphs.items():
    assert len(plus)==len(minus)
    for l in range(5):
        assert sum(comb(q,l) for q in plus)-sum(comb(q,l) for q in minus)==K(d,l)
    print('supports per graph',d,len(plus))
txt=(Path(__file__).resolve().parents[1]/'moments'/'check.txt').read_text()
for p,r,T,gamma,co,values in [(13,5,1,0,[12,1,0],[2,0]),(509,56,47,252,[276,96,421],[192,357])]:
    assert f'p,r,j,s,gamma {p} {r} 3 ' in txt
    assert f'  b, Newton, roots 2 {co} ' in txt
    def P(q):return sum(a*comb(q,i) for i,a in enumerate(co))
    assert (co[2]-T*gamma**2)%p==0
    D=[(sum(map(P,pl))-sum(map(P,mi)))%p for pl,mi in graphs.values()]
    assert D==values
    recovered=[co[0],0,0]
    for d in (2,1):
        recovered[d]=(D[d-1]-sum(K(d,l)*recovered[l] for l in range(d+1,3)))*pow(K(d,d),-1,p)%p
    assert recovered==co
    print('p,r,D,recovery,roots',p,r,D,recovered,[q for q in range(p) if not P(q)%p])
assert all(original(120)[1:])
assert lcm(*range(1,7))==60
assert 60-60//7==52
print('L_1 through L_120 all nonzero. PASS')
