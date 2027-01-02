"""Finite complement in the outer-weight zero bound (integers only)."""
from math import factorial,prod
from grid import value
if not __debug__:
    raise RuntimeError('Tests require assertions enabled.')

def factor(n):
    f={}
    for a in (n,n+2):
        t=2
        while t*t<=a:
            while a%t==0:
                f[t]=f.get(t,0)+1
                a//=t
            t+=1
        if a>1:f[a]=f.get(a,0)+1
    return f

def nu(n,p):
    assert n
    y=0
    while n%p==0:
        n//=p
        y+=1
    return y

def leg(n,p):
    z=0
    while n:
        n//=p
        z+=n
    return z

def required(r,p,v):
    # v_p(D) forced by r or more zeros
    k=r-1
    return k*v-(k-1)//(p-1)-2*leg(k,p)-v-(r-2)*(p==2)

def residue(r,E):
    return (r-1)*(2**(E+1)-2)-3*E*r+6-(E-2)*factorial(r+1)*(r==E)

def check():
    short=[]
    tested=0
    bad=[]
    small=[]
    maxe=0
    for r in range(4,65536):
        f=factor(r)
        B20=prod(p**max(0,20*e-((60+p-2)//(p-1))-20*(p==2)) for p,e in f.items())
        if r>=64 and B20>=r**20:continue
        short.append(r)
        if r>=64: maxe=r
        div=prod(p**max(0,required(r,p,e)) for p,e in f.items())
        if div>r*factorial(r+1):continue
        small.append(r)
        for E in range(4,r+1,2):
            D=residue(r,E)
            assert D
            tested+=1
            if D%div==0 and all(nu(D,p)>=required(r,p,e)+nu(4*r+E-4,p) for p,e in f.items()):
                bad.append((r,E,div,D))
    print('Exceptional depths under rough comparison',len(short),maxe)
    print('After exact divisibility inequality',len(small),small)
    print('Residue tests',tested,flush=True)
    print('survivors',len(bad),[(r,e)for r,e,_,_ in bad][:60])
    assert [(r,E) for r,E,_,_ in bad]==[(4,4),(6,6)]
    for r,E,div,D in bad:
        F=E
        for _ in range(r-1):F=2,F
        L=value(F)
        bound=required(r,2,factor(r)[2])+nu(4*r+E-4,2)+nu(L,2)-(r-1)
        print('r E L forced and actual v2',r,E,L,bound,nu(D,2))
        assert nu(D,2)<bound
    print('Remaining cases 0')
if __name__=='__main__':check()
