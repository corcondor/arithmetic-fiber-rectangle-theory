"""Mark a single input of an iterated Ihara bracket. Uses python-flint."""
from functools import cache
from math import comb, factorial, prod
from flint import fmpz_mpoly_ctx as ring
R=ring.get(['s','y'])
S,Y=R.gens()
ZERO=R.constant(0)
if not __debug__:
    raise RuntimeError('Enable assertions.')
# (-j,h) denotes a slot of frequency s+j with extra exponent y+h.
# ( j,h) denotes a slot of frequency   j with extra exponent   h.
# Coefficients are ordinary multiset coefficients, including a single mark.
@cache
def depth(F):
    if isinstance(F,int):return 1
    return depth(F[0])+depth(F[1])
@cache
def splits(t,d):
    if d==0:return (((),t),)
    if d==len(t):return ((t,()),)
    if t[0]==t[-1]:return ((t[:d],t[d:]),)
    k=t.count(t[0])
    return tuple((t[:i]+a,t[:k-i]+b) for i in range(max(0,d+k-len(t)),min(k,d)+1) for a,b in splits(t[k:],d-i))
@cache
def tok(t):
    h=sum(abs(n) for n,q in t)
    return (-h if t[0][0]<0 else h,sum(q for n,q in t))
@cache
def bi(t):
    n,l=tok(t)
    return (S-n,Y+l) if n<0 else (n,l)
@cache
def excess(F):
    return F-2 if isinstance(F,int) else excess(F[0])+excess(F[1])
@cache
def ux(F,t):
    n,y=bi(t)
    z=0
    for a,b in splits(t,1):
        i,j=bi(a)
        z+=val(F,b)*(n*(j-4)-i*(y+excess(F)-6))
    return z
def dg(F,G,t):
    s=0
    for a,b in splits(t,depth(F)+1):
        c=ux(F,a)
        if not c:continue
        x,y=tok(a)
        j=(x,y+excess(F))
        s+=c*(b.count(j)+1)*val(G,tuple(sorted(b+(j,))))
    return s
@cache
def val(F,t):
    assert len(t)==depth(F)
    if isinstance(F,int):return bi(t)[0]**F
    A,B=F
    z=dg(A,B,t)-dg(B,A,t)
    for a,b in splits(t,depth(A)):
        i,x=bi(a);j,y=bi(b)
        z+=val(A,a)*val(B,b)*(j*(x+excess(A)-2)-i*(y+excess(B)-2))
    return z
def sym(F):
    n=depth(F)
    return val(F,((1,0),)*n),val(F,((-1,0),)+((1,0),)*(n-1))


def top(r,D,E):
    k,T,C=r-1,E-D,D+2
    degree=D*k+E
    return sum((-1)**i*comb(k,i)*prod(T+C*j for j in range(k-i))
               *prod(T-j for j in range(i))*S**(degree-i)*(Y+4*S)**i
               for i in range(k+1))

def highest(r,D,E):
    # all outer exponents. R is a rational function, so clear one
    # denominator per summand, even when E is a multiple of D.
    p=[(S+h)**D-1 for h in range(1,r+1)]
    return sum((-1)**i*comb(r-1,i)*((S+i+1)**E-1)*prod(p[:i]+p[i+1:])
               for i in range(r))

def observed(J,i):
    return sum((int(c)*S**u for (u,v),c in J.to_dict().items() if v==i),ZERO)

def lower(r,E):
    assert r>=E and E>=4 and not E%2
    z=prod((S+j)**2-1 for j in range(1,r+1))
    res=(r-1)*(2**(E+1)-2)-3*E*r+6
    divisor=prod(S+j for j in range(1,r+1))
    b=z//divisor
    assert b*divisor==z
    return factorial(r-1)*((E-2)*z*(1 if E==r else 0)-res*b)

def run(D,E,nr):
    F=E
    for r in range(1,nr+1):
        f,J=sym(F)
        assert not any(j>=r for i,j in J.to_dict())
        assert J(0,0)==r*f
        dr=(r-1)*D+E
        assert J.total_degree()==dr
        high=top(r,D,E)
        assert {xy:v for xy,v in J.to_dict().items() if sum(xy)==dr}==high.to_dict()
        if r>=2:
            assert observed(J,r-1)==highest(r,D,E)
        if D==2 and r>=E:
            assert observed(J,r-1)==0
            assert observed(J,r-2)==lower(r,E)
            assert lower(r,E)(1,0)
            if r==E or (E==4 and r==5):
                print('r E L leading in y at s=1',r,E,2**(r-1)*f,lower(r,E)(1,0))
        F=(D,F)
    print('D E max depth',D,E,nr)
    for u in (ux,val):u.cache_clear()

if __name__=='__main__':
    for D,E,nr in [(2,4,16),(2,6,12),(2,8,11),(2,10,11),(2,12,13),
                   (4,2,8),(4,8,8),(4,10,8),(6,4,7),(8,2,6)]:
        run(D,E,nr)
    print('All homogeneous and vertical leading coefficients agree.')
