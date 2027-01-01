"""Independent Ihara and grid checks. SymPy 1.14.0. Keep assertions enabled."""
from collections import defaultdict
from math import comb, factorial, prod
from functools import cache
from fractions import Fraction as Q
import sympy as z

def advance(h,d):
    # Letter u_i = ad_right(T)^i U. d is the shift in u_d.
    out=defaultdict(int)
    k=defaultdict(int)
    for w,c in h.items():
        out[w+(d,)]+=c
        out[(d,)+w]-=c
        k[w+(0,)]+=c
        k[(0,)+w]-=c
        for i,j in enumerate(w):
            for r in range(j+1):
                b=c*comb(j,r)
                out[w[:i]+(r+d,j-r)+w[i+1:]]+=b
                out[w[:i]+(r,j-r+d)+w[i+1:]]-=b
    for _ in range(d):
        q=defaultdict(int)
        for w,c in k.items():
            for i,j in enumerate(w):q[w[:i]+(j+1,)+w[i+1:]]+=c
        k=q
    for w,c in k.items():out[w]-=c
    return {w:c for w,c in out.items() if c}

def monomial(w,target):
    # Directly expand consecutive gap powers in the vertex variables.
    b,t=1,0
    for n,k in reversed(list(zip(w,target))):
        r=k-t
        if r<0 or r>n:return 0
        t=n-r
        b*=comb(n,r)*(-1)**t
    return b if not t else 0

def words():
    tests=0
    for d,e,mx in [(2,4,6),(4,2,5),(2,6,5),(6,2,4),(4,6,4),(6,4,4),(2,8,4),(8,2,4)]:
        H={(e,):1}
        for m in range(2,mx+1):
            H=advance(H,d)
            value=1-comb(e,d) if e>d else (1-comb(d,e))**(m-1)
            for i in range(m):
                k=(d,)*i+(e,)+(d,)*(m-1-i)
                assert sum(b*monomial(w,k) for w,b in H.items())==value*(-1)**i*comb(m-1,i)
                tests+=1
    print("Ordinary gap words and all positions of the exceptional exponent:",tests,"PASS")

r,h,s,u=z.symbols("r h s u")
@cache
def symbol(lab):
    if len(lab)==1:return lab[0][0]**4
    R=sum(x for x,y in lab)
    S=sum(y for x,y in lab)
    v=0
    for i,(x,y) in enumerate(lab):
        c=(x**2-R**2)*(R*y-x*S)
        if c!=0:v+=c*symbol(lab[:i]+lab[i+1:])
        for j,(a,b) in enumerate(lab[:i]):
            c=(x**2-a**2)*(x*b-a*y)
            if c!=0:v+=c*symbol(((x+a,y+b),)+lab[:j]+lab[j+1:i]+lab[i+1:])
    return z.expand(v)

@cache
def V(m):return z.expand(symbol(((r,s),(h,u))+((1,0),)*(m-2))/factorial(m-2))
def check_symbol():
    for m in range(2,6):
        J=symbol(((r,s),)+((1,0),)*(m-1))/factorial(m-1)
        diff=sum((-1)**i*comb(m-1,i)*((r+i)**2+1) for i in range(m))
        assert z.expand(J-s**(m-1)*diff*prod((r+i)**2-1 for i in range(m)))==0
    f=V(4)
    assert z.expand(f.subs(r,1))==z.expand(f.subs(h,1))==0
    assert f.diff(r,h).subs({r:1,h:1})==0
    F=z.cancel(f/(r-1)/(h-1))
    def N(j):
        return z.cancel(F.subs({r:r+1,h:j+1})*factorial(j)*factorial(j+1)/
                  prod(r+k for k in range(1,4+j))/prod(r+k for k in range(2,6+j)))
    n=N(0)
    assert z.cancel(n.subs(u,0))==0
    assert z.cancel(n.diff(u).subs({s:1,u:0})-12+288/prod(r+k for k in range(1,5)))==0
    assert z.cancel(N(1).subs({s:1,u:0})-432/prod(r+k for k in range(1,6)))==0
    expected=V(4)*(s+u)*((r+h+3)**2-1)-(r**2-1)*s*f.subs(r,r+1)-(h**2-1)*u*f.subs(h,h+1)
    assert z.expand(V(5)-expected)==0
    q5=V(5).diff(r,h).subs({r:1,h:1})
    assert z.expand(q5+228096*s*u*(s**2-3*s*u+u**2))==0
    v6=V(5)*(s+u)*((r+h+4)**2-1)-(r**2-1)*s*V(5).subs(r,r+1)-(h**2-1)*u*V(5).subs(h,h+1)
    q6=v6.diff(r,h).subs({r:1,h:1})
    assert z.expand(q6+8467200*s*u*(s+u)*(s**2-3*s*u+u**2))==0
    print("Symbolic identities J_2 to J_5, V_4, V_5, N, Hessians at 5,6 PASS")
    return F

def hessians(F):
    @cache
    def N(i,j):
        return z.expand(F.subs({r:i+1,h:j+1})*
              factorial(i)*factorial(i+1)*factorial(j)*factorial(j+1)/factorial(i+j+3)/factorial(i+j+5))
    for m in range(5,11):
        k=m-4
        p=z.expand(sum(comb(k,i)*comb(k-i,j)*(-s)**i*(-u)**j*(s+u)**(k-i-j)*N(i,j) for i in range(k+1) for j in range(k+1-i)))
        assert z.expand(p.coeff(u,1)+z.Rational(18*m-24,m)*s**(m-2))==0
        if m==7: assert z.rem(p.subs(u,1),s**2-3*s+1,s)!=0
    print("Mixed coefficient formula and loss of the quadratic factor at depth 7 PASS")

def grid(m,eps,delta):
    # Original y(t) plus eps*t^(m-1)+delta*t^m. Independent insertion recursion.
    Y=[[comb(2*j,j)//(j+1)*i**(j+1) for j in range(m)] for i in range(m+1)]
    for i in range(m+1):
        Y[i][-2]+=eps*i**(m-1)
        Y[i][-1]+=delta*i**m
    def sub(f,g):return tuple(a-b for a,b in zip(f,g))
    def mul(f,g):return tuple(sum(f[i]*g[n-i] for i in range(n+1)) for n in range(m))
    @cache
    def gap(i,j):
        v=sub(Y[j],Y[i])
        return mul(v,v)
    @cache
    def bracket(p):
        if len(p)==2:
            t=gap(*p)
            return mul(t,t)
        n=len(p)-1
        result=(0,)*m
        for i in range(n+1):
            v=sub(gap(p[i-1],p[i]),gap(p[i],p[(i+1)%(n+1)]))
            result=sub(result,mul(tuple(-x for x in v),bracket(p[:i]+p[i+1:])))
        return result
    arr=bracket(tuple(range(m+1)))
    assert all(v==0 for v in arr[:-1])
    return arr[-1]

def check_grid():
    for m in range(4,11):
        a=grid(m,0,0)
        slope=Q(-6*(3*m-4)*factorial(m-1)**2*factorial(m+1)*2,m) if m>=5 else Q(0)
        for eps,delta in [(0,1),(1,0),(-2,3)]:
            assert grid(m,eps,delta)==a+eps*slope
        if m==4:assert a==144000
        print("m, L_m, slope per y(t)+eps*t^(m-1):", m,a,slope)
    print("Direct equal-grid jets PASS")

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Enable assertions")
    words()
    hessians(check_symbol())
    check_grid()
