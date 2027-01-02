"""Integer two-variable calculation for a depth-raising operator."""
from functools import cache
from itertools import permutations
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fourth'))
from seeds import gap_polynomials,verify_lie
from flint import fmpz_mpoly_ctx as ring
R=ring.get(['s','y'])
S,Y=R.gens()
ZERO=R.constant(0)
E=gap_polynomials()['E']
# E denotes four times Brown's seed. -j marks a slot of frequency s+j and extra y.
@cache
def depth(F):
    if F=='a':return 1
    if F=='e':return 4
    return depth(F[0])+depth(F[1])
def ad(F,n,X):
    for i in range(n):X=(F,X)
    return X
def up(n,X):
    return ad('a',n-depth(X),X)
@cache
def splits(t,d):
    if d==0:return (((),t),)
    if d==len(t):return ((t,()),)
    if t[0]==t[-1]:return ((t[:d],t[d:]),)
    k=t.count(t[0])
    return tuple((t[:i]+a,t[:k-i]+b) for i in range(max(0,d+k-len(t)),min(k,d)+1) for a,b in splits(t[k:],d-i))
@cache
def tok(t):
    return (sum(t) if t[0]>0 else t[0]-sum(t[1:]))
@cache
def bi(t):
    n=tok(t)
    return (S-n,Y) if n<0 else (n,0)
@cache
def seed(t):
    if len(t)==1:return bi(t)[0]**2
    z=0
    for a in sorted(set(permutations(t))):
        ns=[];ds=[]
        for elem in a:
            u,y=bi((elem,))
            ns.append(u);ds.append(y-4)
        powers=[[u**i for i in range(8)]for u in ns]
        for h,c in E:
            u=ns[0];q=h[0]+ds[0];v=c*powers[0][h[0]]
            for i in range(1,4):
                j=ns[i];e=h[i]+ds[i]
                v=v*powers[i][h[i]]*(u*e-j*q)
                q+=e+2
                u+=j
            z+=v
    return z
@cache
def ux(F,t):
    n,y=bi(t)
    z=0
    for a,b in splits(t,1):
        i,j=bi(a)
        z+=val(F,b)*(n*(j-4)-i*(y-6))
    return z
def dg(F,G,t):
    s=0
    for a,b in splits(t,depth(F)+1):
        c=ux(F,a)
        if not c:continue
        j=tok(a)
        s+=c*(b.count(j)+1)*val(G,tuple(sorted(b+(j,))))
    return s
@cache
def val(F,t):
    assert len(t)==depth(F)
    if type(F) is str:return seed(t)
    A,B=F
    z=dg(A,B,t)-dg(B,A,t)
    for a,b in splits(t,depth(A)):
        i,x=bi(a);j,y=bi(b)
        z+=val(A,a)*val(B,b)*(j*(x-2)-i*(y-2))
    return z
def sym(F):
    n=depth(F)
    return val(F,(1,)*n),val(F,(-1,)+(1,)*(n-1))

def check():
    if not __debug__:raise RuntimeError('Enable assertions.')
    from grid import record,details
    verify_lie(E)
    X=up(9,'e')
    B=('e',('a','e'))
    x,u=sym(X)
    b,v=sym(B)
    assert not x%4 and not b%16
    x,b=x//4,b//16
    g=gcd(x,b)
    assert (-b//g,x//g)==(12005723569,-29341464528)
    print('unit values',x,b)
    v1=x*v-4*b*u
    assert all(not t%(16*g) for t in v1.coeffs())
    w=v1//(16*g)
    P=details({k:int(t) for k,t in w.to_dict().items()})
    V=(-w)//(288*S*(S+10))
    assert -w==288*S*(S+10)*V
    assert V.to_dict()==P
    assert V(1,0)<0 and V(2,0)<0
    for C in (V.compose(S+3,Y),V.compose(S*0+1,Y+2),V.compose(S*0+2,Y+2)):
        assert C(0,0)>0 and min(C.coeffs())>0
    assert record(P)==Path(__file__).with_name('polynomial.csv').read_text(encoding='ascii')
    print('Two-variable symbol agrees in every coefficient.')
    print('Excess-zero seeds, L value')
    for n in range(4,13):
        t=val(up(n,'e'),(1,)*n)
        assert t and not t%4
        print(n,t//4*2**(n-1))

if __name__=='__main__':check()
