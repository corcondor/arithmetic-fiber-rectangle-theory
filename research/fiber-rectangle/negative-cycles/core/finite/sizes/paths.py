"""Shortest-path coefficients with certified rounding, Python 3.10+, no packages."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from itertools import product
if not __debug__:
    raise RuntimeError("enable assertions")
SCALE=10**72

def law(h,N,sign):
    assert sign in (-1,1) and h%2==0 and N>=2**(h-1)
    # multiply a parity column by a balanced row vector
    bins={h-2*k:comb(h,k) for k in range(h+1) if (-1)**(k+h//2)==sign}
    bins[0]=bins.get(0,0)+N-2**(h-1)
    out=sorted(((v,q) for q,v in bins.items() if v),reverse=True)
    assert sum(v*q for v,q in out)==0 and sum(v for v,q in out)==N
    return out

def interval(bins):
    # Keep the largest multiplicity outermost and recycle its storage.
    ns,qs=zip(*bins)
    N=sum(ns)
    dim=len(ns)
    widths=[prod(n+1 for n in ns[i+1:]) for i in range(dim)]
    length=widths[0]
    lo=[0]*length; hi=[0]*length
    lo[0]=hi[0]=SCALE
    tail=[range(n+1) for n in ns[1:]]
    for outer in range(ns[0]+1):
        for j,m in enumerate(product(*tail)):
            t=outer+sum(m)
            if not t:continue
            z=outer*qs[0]
            l=outer*lo[j]; u=outer*hi[j]
            for i,v in enumerate(m,1):
                if v:
                    z+=v*qs[i]
                    l+=v*lo[j-widths[i]]
                    u+=v*hi[j-widths[i]]
            if t<N:
                num=N-t
                den=t*num+z
            else:
                num,den=1,N
            assert den>0
            lo[j]=l*num//den
            hi[j]=(u*num+den-1)//den
    return Q(lo[-1],SCALE),Q(hi[-1],SCALE)

def decimal(x,n=15):
    k=round(x*10**n)
    return ('-' if k<0 else '')+str(abs(k)//10**n)+'.'+str(abs(k)%10**n).zfill(n)

def fixed(I,n=15):
    l,h=I
    assert l<=h and decimal(l,n)==decimal(h,n)
    return decimal(l,n)

def mult(I,s):
    return tuple(sorted(x*s for x in I))

def compute(h,N):
    a=h//2
    laws=[law(h,N,sign) for sign in (1,-1)]
    states=sum(prod(n+1 for n,q in law0) for law0 in laws)
    plus,minus=map(interval,laws)
    ratio=plus[0]/minus[1],plus[1]/minus[0]
    percent=mult([x-1 for x in ratio],100)
    diff=factorial(h-1)*factorial(a-1)*2**(h-1)
    r=[Q(2*N**h,diff)*(x-1)/(x+1) for x in ratio]
    X=mult(r,Q((-1)**a*factorial(a-1),h)*prod(Q(N+2*i-h-1,N) for i in range(h+1)))
    assert min(mult(r,(-1)**a))>0
    if h==4 and N==9:
        assert ratio[0]<=Q(48547267998125,46324644585351)<=ratio[1]
        assert X[0]<=Q(44452468255480,71153934437607)<=X[1]
    if h==4:
        assert (plus[0]-minus[1])*N**4>diff
    # Only odd N has the specified crossing interpretation.
    return [h,N,h+N,3*a,diff,states,fixed(plus),fixed(minus),fixed(percent,18),
            fixed(r,12),fixed(X,12) if N%2 else 'NA']

if __name__=='__main__':
    print("h N total cycle_length delta_cycles states F_plus F_minus percent_plus_vs_minus R X_odd")
    cases={2:[4,5,6,7,8,9,10,15,33,65,129],
           4:[*range(8,26),29,33,41,49,65,97,129,257,513,1025,2049,4097],
           6:[32,33,34,35,41,49,65,97,129,257,513],
           8:[128,129,130,131,161,193,257]}
    for h,values in cases.items():
        for N in values:
            print(*compute(h,N),flush=True)

