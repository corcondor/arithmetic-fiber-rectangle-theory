"""Use both neighboring scalar residues in the same determinant. Python 3.10+."""
from pathlib import Path
import sys
from math import comb, factorial
from importlib.util import module_from_spec, spec_from_file_location

def load():
    p=Path(__file__).resolve().parent.parent/'momenttransfer/dyadic_window/check.py'
    if len(sys.argv)>1:
        p=Path(sys.argv[1])
    spec=spec_from_file_location("dyadic_two_center",p)
    c=module_from_spec(spec)
    spec.loader.exec_module(c)
    return c

def matrix(check,la,M,d):
    N=122
    p=la+[0]*N
    q=check.shift(la,-1,M)+[0]*N
    r=[1]+[0]*(N-1)
    rows=[]
    for k in range(d+1):
        t=r[:]
        for j in range(d-k+1):
            for i in range(d-j-k+1):
                rows.append([0]*i+t[:N-i])
            t=check.product(t,p,M,N)
        r=check.product(r,q,M,N)
    return rows

def tail(c,T,M):
    # Solve T z = 2^(2(n-83)-1) T_n over Z_2 by testing divisibility
    # of the RHS at every pivot. Input is the transposed evaluation array.
    rows=[r[:84]+[x*2**(2*(k+1)-1)%M for k,x in enumerate(r[84:])] for r in T]
    N=84
    while rows:
        a,i,j=min((c.val(x,M),i,j) for i,row in enumerate(rows) for j,x in enumerate(row[:N]))
        assert a<82
        t=rows.pop(i)
        assert all(x%(2**a)==0 for x in t[N:])
        inv=pow(t.pop(j)>>a,-1,M)
        for r in rows:
            h=(r.pop(j)>>a)*inv%M
            for k,x in enumerate(t):
                r[k]=(r[k]-h*x)%M
        N-=1
    print('PASS integral tail solutions, indices 84 through 121')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O.")
    c=load()
    M,r=c.interpolation()
    assert M==2**84 and all(x%4==0 for x in r)
    M//=4
    la=[0,0]+[((x+y)//4)%M for x,y in zip(r+[0],[0]+r)]
    T=matrix(c,la,M,6)
    ok,a=c.pivots([r[:84] for r in T],M)
    tail(c,T,M)
    print("pivots",*a)
    print("dimension",len(a),"valuation",sum(a),"maximum",max(a))
    assert ok and len(a)==84 and sum(a)==2510 and max(a)==77
    V=sum((factorial(i)&-factorial(i)).bit_length()-1 for i in range(84))
    print("extra Vandermonde valuation",V)
    assert V==3234
    assert factorial(84)*2**(378*15-504)<2**(2510+V)
