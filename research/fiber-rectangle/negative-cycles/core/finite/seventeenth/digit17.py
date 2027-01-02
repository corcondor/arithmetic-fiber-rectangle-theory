"""Run python3 -B digit17.py, Python >=3.10, NumPy and GMP with C++17."""
import os
import subprocess
import tempfile
from third17 import *

def irreducible(P):
    # Y degree 12 at X=6, no factor depending only on X.
    def trim(f):
        a=[int(i)%11 for i in f]
        while a and not a[-1]:a.pop()
        return a
    def rem(a,b):
        a=trim(a)
        while len(a)>=len(b):
            c=a[-1]*pow(b[-1],-1,11)%11
            a=trim(a[:-len(b)]+[v-c*u for u,v in zip(b,a[-len(b):])])
        return a
    def gcd(a,b):
        while b:a,b=b,rem(a,b)
        return a
    h=[]
    for a in P.T:h=gcd(h,trim(a))
    assert len(h)==1
    g=trim([sum(pow(6,j,11)*int(u) for j,u in enumerate(a)) for a in P.T])
    assert len(g)==13
    x=[0,1]
    for i in range(1,13):
        y=[1]
        for _ in range(11):
            y=rem(np.convolve(y,x),g)
        x=y
        if i in [4,6]:
            z=x+[0,0]
            z[1]-=1
            assert len(gcd(g,trim(z)))==1
    assert x==[0,1]

def certify():
    pc=np.zeros((6,13),dtype='int32')
    for (i,j),v in eleven.load()['P'].t.items():pc[i,j]=v
    irreducible(pc)
    irreducible(step_poly()[1])
    print('primitive base polynomials, irreducible at X=6')
    eleven.check()
    verify_cert()
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'direct17'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        Path(__file__).with_name('direct17.cpp'),'-lgmpxx','-lgmp','-o',path],check=True)
        raw=subprocess.check_output([path]).decode().splitlines()
    C,H=np.loadtxt(raw,dtype='int64')
    assert len(C)==23501
    first_check(C,polynomial3(),1331)
    first_check(H%121,step_poly()[0],121)
    print('C mod 1331 and H mod 121 related polynomial checks through X^23500')
    for h in [1,2]:
        assert np.array_equal(H[::11**(2*h-1)][:11]%121,step_values(h))
    for i in range(11):
        assert np.array_equal(evaluate(1,i,66),C[i::11][:66])
    print('matrix digit extraction cross-checked with direct coefficients')
    for h in range(2,5):
        f=effective(h,recover)
        g=C[::11**(h-1)][:f.size]%121
        assert np.all(g==f.T.ravel()[:len(g)])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    certify()
