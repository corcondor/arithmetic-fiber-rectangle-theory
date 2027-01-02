"""Exact weight-shift Hankel, rectangle and Smith checks. Python 3.10+, sympy."""
from math import prod, factorial, comb
from check import recurrence
from sympy import Matrix, ZZ, factorint
from sympy.matrices.normalforms import smith_normal_form

def nodes(a,m):
    d=a-1
    g=[0,1]
    for k in range(2,m+1):
        g.append(sum(comb(k-2,i-1)*2*i**d*(2*(k-i)-(d+2)*i)
                     *g[i]*g[k-i] for i in range(1,k)))
    return [(j*j,m-j+1,g[j]*comb(m-1,j-1)*4**(m-j)*
             prod(l**d-1 for l in range(j+1,m+1))) for j in range(1,m+1)]

def diff(data):
    out=[]
    for x,r,c in data:
        if x==1:
            if r>2:out.append((x,r-2,c*(r-1)*(r-2)))
        else:out.append((x,r,c*(x-1)**2))
    return out

def theory(data):
    a=prod((-1)**comb(r,2)*(c*factorial(r-1))**r*x**(r*(r-1))
           for x,r,c in data)
    return a*prod((x-y)**(2*r*s) for x,r,c in data for y,s,d in data if x>y)

def check(a,m):
    data=nodes(a,m)
    size=sum(r for x,r,c in data)
    A=(a-1)//2
    vals=[recurrence(a,2*i+1,m)[-1] for i in range(max(2*size+3,A+3))]
    assert vals[0]==vals[A]==0
    sq=[x-2*y+z for x,y,z in zip(vals,vals[1:],vals[2:])]
    slope=-(sum((A-1-i)*sq[i] for i in range(A-1)))
    assert slope==A*vals[1]
    assert all(A*u==slope*n+A*sum((n-1-j)*sq[j] for j in range(n-1))
               for n,u in enumerate(vals))
    for mode,(seq,L) in enumerate([(vals,data),(sq,diff(data))]):
        k=sum(r for x,r,c in L)
        def mat(start):
            return Matrix(k,k,lambda i,j:seq[i+j+start])
        T=mat(0)
        det=theory(L)
        assert det!=0 and T.det(method='bareiss')==det
        assert mat(1).det(method='bareiss')==det*prod(x**r for x,r,c in L)
        v=seq
        for x,r,c in L:
            for _ in range(r): v=[b-x*a for a,b in zip(v,v[1:])]
        assert not any(v)
        if (a,m) in [(3,3),(9,3),(3,4),(3,5)]:
            diag=[abs(int(t)) for t in smith_normal_form(T, domain=ZZ).diagonal()]
            assert prod(diag)==abs(det)
            print('a,m',a,m,'Rectangle' if mode else 'Raw','rank',k,
                  'rank mod 41',sum(t%41!=0 for t in diag),
                  'det factors',factorint(det))
            if (a,m)==(9,3):
                print('Smith diagonal:',diag)
                print('first values:',seq[:7])
    return True

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    for m in range(2,7):
        for a in (3,5,7,9,11):
            assert check(a,m)
    print('Full determinants, shifted determinants, recurrence, inversion PASS')
