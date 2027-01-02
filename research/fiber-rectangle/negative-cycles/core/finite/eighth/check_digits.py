"""Independent check of every interpolation node at p=179. Standard library."""
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sixth'))
from lift import ordinary,convolution
from bounds import root


def direct(p,r,B,vals):
    M=p**B
    N=r+p*(B-1)
    assert N+1<p**2
    b,k=ordinary(N,M*p)
    beta=[0]
    for i,t in enumerate(b,1):
        l=i+1
        if l%p==0:
            assert t%p==0
            t//=p
            l//=p
        beta.append(t*pow(l,-1,M)%M)
    # Multiplication by p^j j! at the jth boundary, unscaled in the digit generator by j!.
    for q in range(B):
        n=r+p*q
        c=[0]*n
        c[0]=1
        for d in range(1,n):
            H=0
            for a in range((d-1)//p+1):
                lo,hi=a*p,min(d,(a+1)*p)
                H+=sum(x*y for x,y in zip(c[lo:hi],k[d-hi:d-lo][::-1]))
                if hi<d:H*=hi
            i=n-d
            c[d]=2*i*i*(i+1)*H*(pow(d,-1,M) if d%p else 1)%M
        V=sum(c[d]*beta[n-d] * p**(q-d//p)*(factorial(q)//factorial(d//p)) for d in range(n))
        assert V*pow(c[p*q],-1,M)%M==vals[q]
    print(p,r,B,"node checks passed","necessary residue",root(p,r,B,*vals))

if __name__=="__main__":
    if not __debug__: raise ValueError("Use assertions")
    p,r,B,*v=map(int,Path("digits.txt").read_text().splitlines()[0].split())
    assert p==179
    direct(p,r,B,v)
