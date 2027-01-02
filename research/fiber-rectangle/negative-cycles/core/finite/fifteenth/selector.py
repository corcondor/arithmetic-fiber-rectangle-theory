"""The common root, minimal compatible negative discriminant, and ODE projector."""
from math import gcd, isqrt
from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent
for folder in ['fourteenth','thirteenth']:
    sys.path.insert(0,str(base/folder))
from fields41 import reduced_forms,powers
from curvature import direct
from trace import lie

def run():
    v=2*240+504
    q=264
    t=-720
    p=v//24
    assert v==q-t==984 and p==41
    g=lambda x,d:x*x-x+(1+d)//4
    d=32231
    assert d==167*193 and (2*q-1)**2%p==(-d)%p==36
    assert gcd(v,g(q,d))==246
    assert q%41==t%41==18 and g(18,d)==41*204
    print('first coefficient, inverse pair, ideal norm, common root',v,q,t,246,q%41)
    E=set()
    for line in (base/'fourteenth'/'residues.txt').read_text().splitlines():
        l,r,a,b=map(int,line.split())
        if r<=2 and not a:E.add((l,r))
    assert E=={(7,1),(443,2),(9043,1)}
    print('first failures through 100000',sorted(E))
    D=[i for i in range(7,d+1,8) if i%3==2 and g(q,i)%41==0]
    assert D==[743+984*k for k in range(33)]
    for l in (7,443,9043):
        D=[i for i in D if pow(-i,l//2,l)==1]
        print('after',l,'remaining k',[(i-743)//984 for i in D])
    assert D==[d]
    for i in [32231,39119]:
        assert i%24==23 and g(q,i)%41==0
        assert all(pow(-i,l//2,l)==1 for l,r in E)
        assert all(i%(j*j) for j in range(2,isqrt(i)+1))
    C=dict(powers())
    assert C[1]==(41,35,204) and len(set(C.values()))==242
    assert set(C.values())==set(reduced_forms(-32231))
    print('generator, class number',C[1],len(C))
    L=[0]+[a%41 for m,a,_ in lie(123)]
    H=list(map(int,(Path(__file__).with_name('hilbert41.txt')).read_text().splitlines()[-1].split()))
    assert len(H)==243 and H[-1]==1
    from orbit41 import ujet
    zeros=[]; extra=[]; mask=[]
    for r in range(41):
        u=ujet(r,241)
        delta=(u[41]-u[1])%41
        assert delta==direct(41,r,41)[0]
        lam=-8*r*r*(r+1)*delta%41
        if not lam:zeros.append(r)
        if 1<=r<=39:
            assert L[r] and all(L[r+41*j]==L[r]*pow(lam,j,41)%41 for j in range(3))
        else:
            assert (r==0 or L[r+41]==0) and L[r+82]==0
        c=pow(r-1,20,41)
        assert (1-c)*(1-pow(lam,40,41))%41==0
        if c!=1:mask.append(r)
        elif lam:extra.append(r)
    assert zeros==[0,22,38,40]
    print('multiplier zero set',zeros)
    print('unit rows detected by nonsquare or zero',len(mask),mask)
    print('other unit rows',len(extra),extra)

if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    run()
