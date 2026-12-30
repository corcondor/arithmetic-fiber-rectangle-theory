"""One-sample tests of p-curvature orders. Python >=3.10, C++17."""
from pathlib import Path
from math import isqrt, factorial, lcm
import os
import subprocess
import sys
import tempfile

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'thirteenth'))
import cmroot as cm
from curvature import direct, curvature, first


def v(p,n):
    assert n
    a=0
    while n%p==0:
        a+=1
        n//=p
    return a


def quadratic(rows):
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/'square'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',here/'square.cpp',
                        '-o',exe],check=True)
        result=subprocess.check_output([exe],input=''.join(f'{p} {r}\n' for p,r in rows),text=True)
    return list(map(int,result.split()))


def main():
    if not __debug__:raise RuntimeError('Enable assertions')
    limit=180
    L=[0]+[x for _,x,_ in cm.lie(limit)]
    rows=[(p,r) for p in range(5,61) if all(p%q for q in range(2,isqrt(p)+1))
          for r in range(1,p-1)]
    sc=quadratic(rows+[(509,56),(9043,1)])
    assert sc[-2]==0 and sc[-1]==9043*(64*7134%9043)
    print('L_1074 mod 509^2, L_18087 mod 9043^2, latter divided by 9043')
    print(*sc[-2:],sc[-1]//9043)
    counts=[0]*5
    matrices=0
    leading=0
    print('p r a v(L_{r+ap}) threshold first-through-four')
    for (p,r),S in zip(rows,sc):
        assert S==L[r+2*p]%(p*p)
        K=min(4,(p-1)//2)
        raw=direct(p,r,p*K)
        d=first(raw)
        j=d[0] if d else K+1
        f=2*r*r*(r+1)
        assert S%p==L[r]*(-4*f*raw[0])**2%p
        if not raw[0]:
            assert S==p*(16*f*raw[1]*L[r]%p)
        if d and r+j*p<=limit:
            z=L[r+j*p]
            assert not z%p**(j-1)
            assert z//p**(j-1)%p==(-4)**j*factorial(j-1)*L[r]*f*d[1]%p
            leading+=1
        if p<=13:
            order=(2*(j if d else K)+1)*p
            assert curvature(p,r,order)==((order,4*f*d[1]%p) if d else None)
            matrices+=1
        if L[r]%p==0:continue
        for k in range(1,K+1):
            step=lcm(*range(1,k+1))
            for a in range(step,(limit-r)//p+1,step):
                m=r+a*p
                A=v(p,factorial(m-1))
                V=v(p,L[m])
                cut=A-a//k+1
                assert (V>=cut)==(j>k)
                if j<=k:
                    assert V==A-a//j-v(p,factorial(a//j))
                    y=L[m]//p**V
                    t=a//j
                    ratio=factorial(m-1)//p**A
                    unit=factorial(t)//p**v(p,factorial(t))
                    want=(pow(4,m-r,p)*ratio*pow(factorial(r-1)*unit,-1,p)
                          *L[r]*pow(f*d[1]*pow(j,-1,p),t,p))%p
                    assert y%p==want
                if a<p:
                    assert (V>=a-a//(k+1))==(j>k)
                if k==4 and (p,r) in ((11,6),(13,5)):
                    print(p,r,a,V,cut,j)
                counts[k]+=1
    print('square, leading, curvature checks',len(rows),leading,matrices)
    print('valuation checks by depth',counts[1:])
    for p in [2,3]+sorted(set(x for x,_ in rows)):
        cm.mod=24*p
        V=[1]
        N=min(2*p*p,400)
        E4=[1]+[0]*N
        E6=[1]+[0]*N
        for d in range(1,N+1):
            for i in range(d,N+1,d):
                E4[i]+=240*d**3
                E6[i]-=504*d**5
        for i in range(1,N+1):
            V.append((sum(E4[j]*E4[i-j] for j in range(i+1))-
                      sum(E6[j]*V[i-j] for j in range(1,i+1)))%cm.mod)
        a=1
        while 2*a<=N:
            assert (3503*V[a]-6*V[2*a])%cm.mod==24
            a*=p
    print('Uniform two-coefficient denominator, all primes through 59 OK')
    print('p r m p^4 h v h/v L_m (last four modulo p^2)')
    for p,r in ((5,1),(5,3),(7,1)):
        cm.p=p
        cm.mod=p*p
        m=2*p+r
        R=cm.polynomial(cm.grid(m))
        h,w=cm.extract(R,p**4)
        product=h*pow(w,-1,cm.mod)%cm.mod
        assert product==L[m]%cm.mod
        print(p,r,m,p**4,h,w,product,L[m]%cm.mod)


if __name__=='__main__':main()
