"""Integer proof for the layers m = -1 (mod 13). Only the standard library."""
from collections import Counter
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import os
import subprocess
import sys
from tempfile import TemporaryDirectory

p=13
here=Path(__file__).resolve().parent
prev=here.parent/'twelfth'
sys.path.insert(0,str(prev))
from minus import beta, solveC


def data(full):
    saved=(here/'rows13.txt').read_text()
    if full:
        with TemporaryDirectory() as tmp:
            cmd=[os.environ.get('CXX','c++'),'-O3','-std=c++17',
                 str(here/'seed13.cpp'),'-o',tmp+'/test']
            subprocess.run(cmd,check=True)
            direct=subprocess.check_output([tmp+'/test',prev/'p13t1.txt'],cwd=here,text=True)
            assert direct==saved
    rows=[[0]+[int(z,p) for z in x] for x in saved.splitlines()]
    assert len(rows)==18 and set(map(len,rows))=={92}
    return rows[:9],rows[9:]


def expand(M):
    b=[0,1,10,6,11,8,7,10,11]
    X=[[int(i==j) for j in range(9)] for i in range(9)]
    for V in (X,M):
        for l in range(547):
            V.append([-sum(x*y for x,y in zip(b,z))%p for z in zip(*V[-9:])])
        assert V[1:10]==V[547:556]
    assert M[0]==M[546]
    return M[:546]


def law(C,H,b,k,d):
    # Use the variable Z=pq, ordinary polynomials over F_p modulo Z^(d+1).
    def add(x,y):
        return [(a+b)%p for a,b in zip(x,y)]
    def mul(x,y):
        return [sum(x[j]*y[i-j] for j in range(i+1))%p for i in range(d+1)]
    def scale(x,c):
        return [t*c%p for t in x]
    def inv(x):
        u=pow(x[0],-1,p)
        a=[u]
        for i in range(1,d+1):
            a.append(-u*sum(a[j]*x[i-j] for j in range(i))%p)
        return a
    def dot(X,j):
        return [sum(x[a]*X[j-i] for i,x in enumerate(V[:j+1]))%p for a in range(d+1)]
    def ev(F,t):
        x=F[-1]
        for r in F[-2::-1]:x=add(r,mul(t,x))
        return x
    one=[1]+[0]*d
    Z=[0,1]+[0]*(d-1)
    V=[one]
    A=[]
    for j in range(1,(d+1)*p+1):
        z=dot(H,j)
        if j%p:
            y=mul(add(Z,scale(one,b)),inv(add(Z,scale(one,j))))
            V.append(scale(mul(z,y),2))
        else:
            A.append(scale(z,2*b))
            V.append(scale(z,2))
    D=[dot(C,b+p*l) for l in range(d+1)]
    assert A[0][0]==2*b*(H[p]-H[1])%p
    if k!=1:return A,D
    R=A[0]
    for _ in range(d):
        R=ev(A,mul(Z,inv(R)))
    return ev(D,mul(Z,inv(R)))


def phase(H,n):
    # Coefficient E_n for b=1, via the inversion formula.
    y=[1]
    for i in range(1,n+1):
        y.append(2*n*sum(y[i-j]*H[p*j] for j in range(1,i+1))*pow(i,-1,p)%p)
    return 2*sum(y[n-j]*(H[p*j]-H[j]) for j in range(1,n+1))*pow(n,-1,p)%p


def main():
    C,H=map(expand,data(bool(sys.argv[1:])))
    B,K=beta(p*p*7,p)
    assert ([0]+solveC(-1,K,B,p))[::p]==C[0]
    print('Cartier recurrence period 546, 91 entries per series, first seed row checked')
    ks=Counter()
    probes=Counter()
    bounds=Counter()
    costs=[]
    types=Counter()
    for h,(c,v) in enumerate(zip(C,H),1):
        k=next(j for j in range(1,4) if v[j]!=v[j*p])
        ks[k]+=1
        total=0
        if k>1:
            assert h>=7
            phase0=[phase(v,u) for u in range(1,8)]
            assert phase0[:k-1]==[0]*(k-1) and phase0[k-1]!=0
            l=next(j for j in range(k+1,8) if j%k and phase0[j-1])
        for b in range(1,p):
            if k==1:
                prefix=[1]
                for n in range(1,b+1):
                    prefix.append(2*b*pow(n,-1,p)*sum(z*v[n-a] for a,z in enumerate(prefix))%p)
                if sum(z*c[b-i] for i,z in enumerate(prefix))%p:
                    j=0
                else:
                    j=next(j for j,x in enumerate(law(c,v,b,k,4)) if x)
                    assert j>0
                bounds[k,j]+=1
                total+=j
                continue
            A,D=law(c,v,b,k,2)
            assert not any(a[0] for a in A[:k-1])
            assert A[k-1][0]==k*b*phase0[k-1]%p
            i=next((j for j in range(k) if D[j][0]),k)
            if i==k:
                assert k==2 and (D[2][0]+A[1][0]*D[0][1])%p
            types[k,l,i]+=1
            theta=Q(13*k,12*(k+1))
            w=Q(1,4) if k==2 else Q(11,60)
            assert k*(w+Q(1,12))<=theta and 1-w-theta>0
            for e in range(k):
                j=next(j for j in range(k) if (i+l*j)%k==e)
                u=i+l*j
                q=u//k
                a=q-j
                assert u<=12 and 0<=a<=3 and i<l
                probes[k,a]+=1
                N=ceil((a+theta*(e+Q(b,p))/k)/w)-1
                # For e=i the reduced interpolation is a constant unit.
                if e==i:
                    assert k*N+e<=12
                    N=0
                elif l==k+1 and e>i and k*N+e<=12:
                    N=e-i
                total+=N
                bounds[k,N]+=1
        costs.append(total)
    assert sum(costs)==1688 and max(costs)==134 and costs.count(0)==182
    print('layers by k',sorted(ks.items()))
    print('singular cases (k,l,i)', sorted(types.items()))
    print('sample valuations at most a by (k,a)',sorted(probes.items()))
    print('progression counts by (k,bound)',sorted(bounds.items()))
    print('total',sum(costs),'maximum',max(costs),'excluded',costs.count(0))
    print('upper bounds for h = 1,...,546 modulo 546')
    for i in range(0,546,21):
        print(' '.join(map(str,costs[i:i+21])))


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['full']):
        sys.exit('Run python3 -B minus13.py [full] with assertions enabled')
    main()
