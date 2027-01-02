"""Check the depth-nine operation by direct substitution in the original lattice.
Python 3.10+, no packages. No Poisson brackets or files used for the interpolation.
"""
from functools import cache
from math import comb, factorial, gcd
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Please enable assertion checks.")
Z=(0,)*9
ONE=(1,)+(0,)*8

def mul(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(9))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def scale(c,a):
    return tuple(c*x for x in a)
def y(l):
    return tuple(comb(2*i,i)//(i+1)*l**(i+1) for i in range(9))
def vv(j,z):
    # v(j*lambda)^z where v(t)=(1-4t)^(-1/2)
    a=[1]
    for i in range(1,9):
        x=a[-1]*2*j*(z+2*(i-1))
        assert x%i==0
        a.append(x//i)
    return tuple(a)

@cache
def gap(i,j):
    return sub(y(i),y(j))

def exceptional(t):
    # Cyclic formula before passing to gap coordinates
    h=Z
    for i in range(5):
        a,b,c,d,e=t[i:]+t[:i]
        u,v=gap(e,d),gap(c,b)
        m=sub(mul(v,v),mul(u,u))
        h=add(h,mul(mul(u,v),mul(m,mul(m,m))))
        u,v=gap(c,d),gap(e,d)
        g,g2=add(u,v),sub(u,v)
        x=mul(mul(gap(a,b),mul(u,v)),mul(g2,g2))
        h=sub(h,mul(x,mul(g,mul(g,g))))
    return h

@cache
def depth(F):
    if F=='A':return 1
    if F=='E':return 4
    return depth(F[0])+depth(F[1])

X='E'
for _ in range(5):X=('A',X)
Y=('E',('A','E'))

def insert(P,Q,t):
    n=depth(P)
    acc=Z
    for i in range(depth(Q)):
        c=sub(ev(P,t[i:i+n+1]),ev(P,t[i+1:i+n+2]))
        acc=add(acc,mul(c,ev(Q,t[:i+1]+t[i+n+1:])))
    return acc

@cache
def ev(F,t):
    assert len(t)==depth(F)+1
    if F=='A':
        a=gap(t[1],t[0])
        return mul(a,a)
    if F=='E':
        return exceptional(t)
    P,Q=F
    m,n=depth(P),depth(Q)
    v=sub(mul(ev(Q,t[:n+1]),ev(P,t[n:])),mul(ev(P,t[:m+1]),ev(Q,t[m:])))
    return add(v,sub(insert(P,Q,t),insert(Q,P,t)))

def interpolate(u):
    # standard power coefficients, Newton interpolation on 0,1,...,len(u)-1
    z=[0]*len(u)
    a=[1]
    for i in range(len(z)):
        assert u[0]%factorial(i)==0
        for j,c in enumerate(a):
            z[j]+=u[0]//factorial(i)*c
        u=[y-x for x,y in zip(u,u[1:])]
        a=[x-i*y for x,y in zip([0]+a,a+[0])]
    return z

def expand(t):
    a=[interpolate(row)for row in t]
    cols=[interpolate(list(col)) for col in zip(*a)]
    return {(i,j):v for j,col in enumerate(cols)for i,v in enumerate(col) if v}

def on_grid():
    t=tuple(range(10))
    x,g=ev(X,t),ev(Y,t)
    assert x[:8]==Z[:8]==g[:8]
    assert x[8]%256==g[8]%256==0
    x,g=x[8]//256,g[8]//256
    b=gcd(x,g)
    m,l=-g//b,x//b
    print('unit values',x,g,'primitive coefficients',m,l)
    assert (m,l)==(12005723569,-29341464528)
    data=[]
    for s in range(27):
        slots=[]
        for i in range(9):
            u=tuple(j+(s if j>i else 0) for j in range(10))
            slots.append(add(scale(m,ev(X,u)),scale(l,ev(Y,u))))
        samples=[]
        for d in range(9):
            H=Z
            for i,z in enumerate(slots):
                H=add(H,mul(vv(i,4*s+d),z))
            assert H[:8]==Z[:8] and H[8]%(2**8)==0
            samples.append(H[8]//256)
        data.append(samples)
        ev.cache_clear()
    print('27 x 9 polynomial samples, lower orders vanished')
    return expand(data)

def details(J):
    assert max(i for i,j in J)==18 and max(j for i,j in J)==8
    # J = -288 s(s+10) P
    c=0
    for t in J.values():c=gcd(c,t)
    assert c==288
    P={}
    for j in range(9):
        for k in range(16,-1,-1):
            t=-J.get((k+2,j),0)//288-10*P.get((k+1,j),0)
            if t:P[k,j]=t
        assert J.get((1,j),0)==-2880*P.get((0,j),0)
        assert (0,j) not in J
    def shifted(a,b):
        return {(m,n):c for m in range(17)for n in range(9)
                if (c:=sum(v*comb(i,m)*comb(j,n)*a**(i-m)*b**(j-n)
                    for (i,j),v in P.items()if i>=m and j>=n))}
    print('J and P nonzero coefficients',len(J),len(P))
    for a in (1,2):
        old={j:t for (i,j),t in shifted(a,0).items()if i==0}
        assert old[0]<0 and all(old[j]>0 for j in range(1,9))
        r={j:t for (i,j),t in shifted(a,2).items()if i==0}
        assert all(r[j]>0 for j in range(9))
        print('s',a,'P(s,0)',old[0],'P(s,2)',r[0],'terms',len(r))
    W=shifted(3,0)
    assert len(W)==117 and W[0,0] and min(W.values())>0
    print('P(s+3,d) size, minimum, constant',len(W),min(W.values()),W[0,0])
    return P

def record(Q):
    return 's,d,coefficient\n'+''.join(f'{i},{j},{Q[i,j]}\n' for i,j in sorted(Q))

if __name__=='__main__':
    r=record(details(on_grid()))
    f=Path(__file__).with_name('polynomial.csv')
    if '--write' in sys.argv:
        f.write_text(r,encoding='ascii',newline='\n')
    assert r==f.read_text(encoding='ascii')
    print('Grid verification complete.')
