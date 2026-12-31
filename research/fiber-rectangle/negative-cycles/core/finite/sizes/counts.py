"""Negative simple cycles in the complete signed graph. Python 3.10+, standard library."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, perm
if not __debug__:raise RuntimeError("Enable assertions")

def columns(h,N,sign):
    # bit 1 means a minus sign.  The padded row sum is -(N mod 2).
    size=1<<(h-1)
    assert h>=4 and not h%2 and N>=size and sign in (-1,1)
    base=[z for z in range(2*size) if (-1)**z.bit_count()==sign]
    t=N-size
    return base+[0]*(t//2)+[2*size-1]*((t+1)//2)

def canonical(w):
    return min(v[i:]+v[:i] for v in (w,w[::-1]) for i in range(len(w)))

def signed_injections(col,w):
    # Each marked slot is on at least one cross edge.
    masks=[]
    for i,c in enumerate(w):
        a=1<<i
        b=1<<((i+1)%len(w))
        if c==1:masks.append(a^b)
        elif c==2:masks.extend([a,b])
    t=len(masks)
    V=[1]+[0]*((1<<t)-1)
    for z in col:
        weights=[(-1)**(z&m).bit_count() for m in masks]
        # A column label can be assigned at most once.
        for j in range((1<<t)-1,0,-1):
            u=j
            while u:
                bit=u&-u
                V[j]+=weights[bit.bit_length()-1]*V[j-bit]
                u-=bit
    return (-1)**w.count(0)*V[-1]

def count(h,N,sign,last):
    col=columns(h,N,sign)
    assert len(col)==N
    assert all(sum((-1)**((z>>i)&1) for z in col)==-(N%2) for i in range(h))
    @cache
    def weight(w):
        return signed_injections(col,w)
    ans={}
    for j in range(3,last+1):
        # Each term is the negative-cycle count for exactly k active vertices.
        val=0
        for k in range(max(1,j-N),min(j,h)+1):
            q=j-k
            L=0
            for w,mult in gap_types(k,q).items():
                u=sum(w)
                L+=mult*weight(w)*perm(N-u,q-u)
            numerator=perm(h,k)*(comb(j-1,k-1)*perm(N,q)-L)
            assert numerator>=0 and numerator%(4*k)==0
            val+=numerator//(4*k)
        assert 0<=val<=perm(h+N,j)//(2*j)
        ans[j]=val
    return ans

@cache
def gap_types(k,q):
    out=Counter()
    for w in product(range(3),repeat=k):
        e=q-sum(w)
        b=w.count(2)
        if e>=0:
            mult=comb(e+b-1,b-1) if b else int(e==0)
            if mult:out[canonical(w)]+=mult
    assert sum(out.values())==comb(k+q-1,k-1)
    return out

def direct(h,N,sign,last):
    # Label-by-label dynamic programming of simple paths closed at their least vertex.
    col=columns(h,N,sign)
    def edge(i,j):
        i,j=sorted((i,j))
        return int(j<h or (i<h and (col[j-h]>>i)&1))
    n=h+N
    a={j:0 for j in range(3,last+1)}
    for first in range(h):
        dp={(0,first,0):1}
        for j in range(2,last+1):
            new=Counter()
            for (used,tail,parity),w in dp.items():
                for v in range(first+1,n):
                    if used>>v&1:continue
                    s=parity^edge(tail,v)
                    if j>=3 and s!=edge(v,first):a[j]+=w
                    if j<last:new[used|1<<v,v,s]+=w
            dp=new
    assert all(v%2==0 for v in a.values())
    return {j:v//2 for j,v in a.items()}

def rectangles(h,N):
    c=N-(1<<(h-1))
    return comb(h,2)*((N*N-c*c)//4)

def interpolate(ys,x0,step):
    # Inverse Vandermonde by Newton forward differences. Coefficients in powers of N.
    a=[Fraction(0)]*len(ys)
    q=[Fraction(1)]
    while ys:
        for i,v in enumerate(q):a[i]+=ys[0]*v
        q=[(u-x0*v)/(step*len(q)) for u,v in zip([0]+q,q+[0])]
        x0+=step
        ys=[v-u for u,v in zip(ys,ys[1:])]
    return tuple(a)


def compressed(h,N,sign):
    # For N=2^(h-1) or 2^(h-1)+1, sum over components, not vertices.
    M=1<<(h-1)
    assert N in (M,M+1)
    def c(i):
        return (-1)**(i-1)*factorial(i-1)
    @cache
    def B(k,b):
        if b==0:return int(k==0)
        if k<b:return 0
        return M*sum(comb(b-1,u-1)*comb(l-1,u-1)*c(l+u)*B(k-l,b-u)
                     for u in range(1,b+1) for l in range(u,k-(b-u)+1))
    def signed(k,q):
        if q==0:return (-1)**k
        L=int(q==1)*(N-M)*k*(-1)**(k-1)
        if k==h and 2*q==h:L+=2*(-1)**q*c(q)*M*sign
        if q==k:L+=M*c(k)
        for b in range(1,min(k,q-k)+1):
            v=k*comb(q-k-1,b-1)*B(k,b)*perm(N-k-b,q-k-b)
            assert v%b==0
            L+=v//b
        return L
    out={}
    for j in range(3,3*h//2+1):
        v=0
        for k in range(max(1,j-N),min(j,h)+1):
            q=j-k
            a=perm(h,k)*(comb(j-1,k-1)*perm(N,q)-signed(k,q))
            assert a>=0 and a%(4*k)==0
            v+=a//(4*k)
        out[j]=v
    return out

def main():
    print("h N total rectangles b3,...,b_(3h/2-1) b_(3h/2)(+) b_(3h/2)(-) difference")
    vals={}
    for h,N in [(4,N) for N in range(8,24)]+[(6,32),(6,33),(6,34),(6,35),(8,128),(8,129),(8,130),(8,131)]:
        a=h//2
        j=3*a
        A,B=[count(h,N,e,j) for e in (1,-1)]
        assert all(A[l]==B[l] for l in range(3,j))
        diff=A[j]-B[j]
        assert diff==factorial(h-1)*factorial(a-1)*(1<<(h-1))
        print(h,N,h+N,rectangles(h,N),*A.values(),B[j],diff)
        if N<=(1<<(h-1))+1:
            assert A==compressed(h,N,1) and B==compressed(h,N,-1)
        if h==4:
            e=N%2
            assert A[3]==N**2+6*N-20-e
            assert A[4]==N**3+N**2+18*N-24+e*(5-N)
            assert A[5]==N**4+N**3+6*N**2-108*N+480+e*(-N**2+5*N+12)
            assert 2*A[6]==2*N**5-3*N**4-2*N**3+48*N**2+144*N-1312+e*(-2*N**3+18*N**2+26*N-423)
            vals[N]=A
            if N in (8,9,11):
                assert A==direct(h,N,1,j) and B==direct(h,N,-1,j)
    print("Independent labelled path check at h=4, N=8,9,11: passed")
    print("h=4, coefficients of b_j(+) in ascending powers of N")
    for e in (0,1):
        for j in range(3,7):
            ys=[vals[8+e+2*i][j] for i in range(j)]
            coef=interpolate(ys,8+e,2)
            for N,v in vals.items():
                if N%2==e:assert sum(z*N**i for i,z in enumerate(coef))==v[j]
            print("parity",e,"length",j,*coef)

    print("Component recurrence for larger sizes: h N total j b_j(+) b_j(-) difference")
    for h in (10,12,14,16,18,20):
        N=(1<<(h-1))+1
        j=3*h//2
        A,B=[compressed(h,N,sign) for sign in (1,-1)]
        assert all(A[l]==B[l] for l in range(3,j))
        diff=A[j]-B[j]
        assert diff==factorial(h-1)*factorial(h//2-1)*(1<<(h-1))
        print(h,N,h+N,j,A[j],B[j],diff)

if __name__=="__main__":main()
