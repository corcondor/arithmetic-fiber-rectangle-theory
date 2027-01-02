"""Exact checks for v2.md. Python 3.10+, standard library.
Compute V_m(1+u) from the Leibniz recurrence for D_A^(n-m) F_m
and independently by the path formula, then interpolate in u.
The assert checks of polynomial reductions are coefficientwise.
"""
from math import factorial as fac,comb
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("Run without -O.")

def exact(a,b):
    q,r=divmod(a,b)
    assert not r
    return q

def M(i,j,u): 
    x=i+u
    return (x+j)*(2*(x-j)*(x*(j-1)-j*(i-1))-x*j)
def K(d,l,a,u):
    x=l+a
    y=d+u
    return x*x*y+2*y*(2*x+y)*(d*x-(l-1)*y)
def values(N,u):
    g=[0,1]; f=[0,1]
    for n in range(2,N+1):
        g.append(exact(sum(comb(n-2,i-1)*g[n-i]*M(i,n-i,0)*g[i] for i in range(1,n)),2))
        f.append(sum(comb(n-2,i-1)*g[n-i]*M(i,n-i,u)*f[i] for i in range(1,n)))
    a=[n**4*g[n] for n in range(N+1)]
    b=[(n+u)**4*f[n] for n in range(N+1)]
    def val(m):
        den=(1+u)*(m+1+u)
        return exact((-1)**(m+1)*((1+u)*a[m]+b[m]),den)
    out=[None,val(1)]
    for m in range(1,N):
        aa=[0]*(N+1);bb=[0]*(N+1)
        for n in range(m+1,N+1):
            aa[n]=a[n];bb[n]=b[n]
            for d in range(m,n):
                l=n-d;c=comb(n-m-1,d-m)
                aa[n]+=c*a[d]*g[l]*K(d,l,0,0)
                bb[n]+=c*(b[d]*g[l]*K(d,l,0,u)+a[d]*f[l]*K(d,l,u,0))
        a,b=aa,bb;out.append(val(m+1))
    # The independent path order uses skip products and the two-channel matrix.
    for target in range(2,N+1):
        def path():
            A=[comb(target-1,d-1)*d**4*g[d] if d else 0 for d in range(target+1)]
            B=[comb(target-1,d-1)*(d+u)**4*f[d] if d else 0 for d in range(target+1)]
            for d in range(1,target):
                for l in range(1,target-d+1):
                    # skip product divided by (l-1)!
                    c=comb(target-d-1,l-1)
                    A[d+l]+=c*A[d]*g[l]*K(d,l,0,0)
                    B[d+l]+=c*(B[d]*g[l]*K(d,l,0,u)+A[d]*f[l]*K(d,l,u,0))
            return exact((-1)**(target+1)*((1+u)*A[target]+B[target]),
                         (1+u)*(target+1+u))
        assert path()==out[target]
    return out
def interpolate(vals):
    coeff=[0]*len(vals)
    base=[1]
    while vals:
        for i,b in enumerate(base): coeff[i]+=Q(vals[0]*b,fac(len(base)-1))
        vals=[y-x for x,y in zip(vals,vals[1:])]
        base=[x-(len(base)-1)*y for x,y in zip([0]+base,base+[0])]
    assert all(c.denominator==1 for c in coeff)
    return list(map(int,coeff))
def gen(N):
    vs=[values(N,i) for i in range(2*N+1)]
    return [None]+[interpolate([row[m] for row in vs[:2*m+1]]) for m in range(1,N+1)]

def shift(a):
    return [sum(comb(j,i)*x*(-1)**(j-i) for j,x in enumerate(a) if j>=i)
            for i in range(len(a))]

def main():
    N=34
    polys=gen(N)
    ref={2:[4,-2,6,2,-1],3:[-23,41,139,-28,-29,5,3],
         4:[-4749,6762,-138,-5715,630,1089,-12,-102,-15]}
    for m in range(2,N+1):
        a=polys[m]               # V_m(1+u)
        p=shift(a)               # V_m(t)
        if m in ref:
            assert p==ref[m]
        else:
            b=polys[m-2]          # E(1+u)=u^4+u modulo two
            e=[x+y for x,y in zip([0]+b+[0]*3,[0]*4+b)]
            assert all((x-y)%2==0 for x,y in zip(a,e))
        r=m//2
        order=next(i for i,y in enumerate(a) if y%2)
        assert order==(0 if m==2 else r+3*(m%2))
        # Additional check of scales.md for every s with 2^s dividing m.
        for s in range(1,(m&-m).bit_length()):
            h=m>>s
            for i in range(1,len(a)+1):
                coeff=a[i-1]+(a[i] if i<len(a) else 0)
                z=exact(coeff*2**(s*i),2**(m-h))
                j=i-((h+1)//2)
                assert z%2==(comb(h//2,j)%2 if j>=0 else 0)
        if m>=6 and m%2==0:
            initial=[]
            for i,y in enumerate(a):
                z=exact(y*2**i,2**r)
                j=i-((r+1)//2)
                expect=comb(r//2,j) if j>=0 else int(i==0 and r==4)
                assert (z-expect)%2==0
                if z%2:
                    initial.append(i)
            print("depth",m,"ord at 1 mod 2",order,"initial degrees",*initial)
    print("PASS path and Leibniz recurrences, low polynomials and reductions")

if __name__=='__main__':
    main()

