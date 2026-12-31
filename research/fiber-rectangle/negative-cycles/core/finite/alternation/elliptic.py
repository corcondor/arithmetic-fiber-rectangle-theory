"""Depth-two and depth-three certificates in the signed logarithm.
Standard Python 3.10+. Grid checks use integer arithmetic, no MZV approximation.
"""
from math import comb
from fractions import Fraction as Q
from itertools import combinations
if not __debug__:
    raise RuntimeError("Enable assertions")

def bracket(k,l,u,v):
    x,y,z=u*u,v*v,(u+v)**2
    return x**k*z**l-x**l*z**k+y**k*(x**l-z**l)-y**l*(x**k-z**k)

def poly(k,l):
    # y_1=x, y_2=z. Exponent of x is the array index.
    n=2*(k+l)
    coeff=[0]*(n+1)
    for a,b,sg in ((2*k,2*l,1),(2*l,2*k,-1)):
        coeff[a]+=sg
        for t in range(a+1):
            c=sg*(-1)**t*comb(a,t)
            coeff[b+t]+=c
            coeff[t]-=c
    return coeff

def grid_L(k,l):
    p=poly(k,l)
    assert sum(a*2**i for i,a in enumerate(reversed(p)))==0
    # (A1,A2)=(1-2x,2-2x)+O(x^2)
    return -sum((len(p)-1+i)*a*2**(len(p)-1-i) for i,a in enumerate(p))

def normalized(k,l):
    a=k+l+2
    return -Q(4*a*(2*a-2),3)*grid_L(k,l)

def cyclic(v):
    if len(v)==2:
        return (v[1]-v[0])**4
    return sum(((z-v[i-1])**2-(v[(i+1)%len(v)]-z)**2)
               *cyclic(v[:i]+v[i+1:]) for i,z in enumerate(v))

def taylor(r,k):
    # Extract [t^k] via finite polynomial interpolation for order r.
    # Each input i+(i^2-4i)t+(2i-4)(i^2-4i)t^2 matches A_i through t^2.
    from math import factorial
    n=4*(r+1)
    vals=[cyclic([i+(i*i-4*i)*t*(1+(2*i-4)*t) for i in range(r+1)])
          for t in range(n+1)]
    out=0; pol=[1]
    for d in range(n+1):
        if k<len(pol):
            out+=Q(vals[0]*pol[k],factorial(d))
        vals=[b-a for a,b in zip(vals,vals[1:])]
        pol=[q-d*p for p,q in zip(pol+[0],[0]+pol)]
    return out

def nonzero(k,l):
    return -4*(k*(4**l-1)-l*(4**k-1))

if __name__=="__main__":
    for k,l in combinations(range(1,22),2):
        assert grid_L(k,l)==nonzero(k,l)<0
        p=poly(k,l)
        for u,v in [(2,3),(-2,3),(5,-4)]:
            assert bracket(k,l,u,v)==sum(a*u**j*(u+v)**(len(p)-1-j) for j,a in enumerate(p))
    print("210 depth-two pairs: derivative and sign pass")
    for u in range(1,21):
        for v in range(u+1,22):
            D=u*u+u*v+v*v
            V=u*v*(u+v)
            phi=V*(u-v)*(2*u+v)*(u+2*v)
            j=Q(256*D**3,V**2)
            assert j-1728==Q(8*phi,V**2)**2
            assert bracket(1,2,u,v)==phi
            assert bracket(2,3,u,v)==D**2*phi
            assert bracket(1,4,u,v)==3*bracket(2,3,u,v)
            w=Q(bracket(1,5,u,v)*bracket(1,3,u,v),bracket(2,3,u,v)**2)
            assert 512/(w-8)==j
            rec=[1]
            for n in range(1,21):
                rec.append(2*rec[n-1]-(rec[n-2] if n>=2 else 0)+(256/j*rec[n-3] if n>=3 else 0))
                assert rec[n]==Q(bracket(1,n+2,u,v),phi*D**n)
    print("210 nonsymmetric triples: shape and generating function through t^20 pass")
    print("h p q L signed_log_pairing")
    for k,l in ((1,2),(1,3),(1,4),(2,3),(1,5)):
        print(2*(k+l+2),2*k+1,2*l+1,grid_L(k,l),normalized(k,l))
    for k,l,j0 in [(1,3,3),(1,4,4),(2,3,4)]:
        print("reference",2*k+1,2*l+1,"cut",poly(k,l)[j0],"coordinate",normalized(k,l)/poly(k,l)[j0])
    L3=taylor(3,2)
    assert taylor(3,1)==0 and L3==1728
    T=-252*L3
    assert T==-435456 and T/(-5)==Q(435456,5)
    assert normalized(1,4)==3*normalized(2,3)
    A=normalized(1,3);B=normalized(2,3)
    assert Q(4,3)*(A/480)**2==Q(4,3)*(B/1008)**2==-T/252
    assert 512/(Q(grid_L(1,5)*grid_L(1,3),grid_L(2,3)**2)-8)==L3
    print("14 rows, triple cut",T,"coordinate",-T/5)
    print("j from square, cross-weight and triple identities",L3)
