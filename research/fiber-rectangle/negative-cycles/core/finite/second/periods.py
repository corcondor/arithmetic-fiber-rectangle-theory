"""Exact formal expressions for theta_a. Python 3.10+, sympy and mpmath.
D_p_q = sum_{n>m>=1} n^(-p) m^(-q). No numerical relation finding.
"""
from functools import cache
from math import comb, factorial as fac
import sympy as s
import mpmath as mp
from sys import argv
R=s.Rational
u,v,t,r,z=s.symbols('u v t r z')  # t=exp(-u), r=exp(-v)

@cache
def Z(p):
    if p==1: return s.S.Zero  # constant term in -log(epsilon)
    return s.zeta(p) if p%2==0 else s.Symbol(f'Z{p}')

@cache
def reduced(w):
    """Ordinary stuffle and shuffle, plus Euler's formula for D(w-1,1)."""
    xs={p:s.Symbol(f'D_{p}_{w-p}') for p in range(2,w)}
    rel=[xs[w-1]-(w-1)*Z(w)/2+sum(Z(j)*Z(w-j) for j in range(2,w-1))/2]
    for p in range(2,w-1):
        q=w-p
        rel.append(xs[p]+xs[q]+Z(w)-Z(p)*Z(q))
        rel.append(sum(comb(q+i-1,i)*xs[q+i] for i in range(p))+
                   sum(comb(p+i-1,i)*xs[p+i] for i in range(q))-Z(p)*Z(q))
    # Choose free variables by eliminating the outermost pairs first.
    order=sorted(xs,key=lambda p:(abs(w-2*p),-p),reverse=True)
    syms=[xs[p] for p in order]
    sol=next(iter(s.linsolve(rel,syms)))
    return dict(zip(order,sol))

@cache
def D(p,q):
    if p==1:
        return -Z(2)/2 if q==1 else -D(q,1)-Z(q+1)
    return reduced(p+q)[p]

@cache
def H(p,a):
    """Finite part of the positive tail from max(1,a)."""
    return Z(p)-sum(R(1,i**p) for i in range(1,a))

@cache
def strip(p,q,c,b):
    """Sum 1/((m+c)^p m^q), m>=max(b,1,1-c)."""
    m=max(b,1,1-c)
    if c==0: return H(p+q,m)
    return sum(R((-1)**j*comb(p+j-1,j),c**(p+j))*H(q-j,m) for j in range(q))+sum(
        R((-1)**j*comb(q+j-1,j),(-c)**(q+j))*H(p-j,m+c) for j in range(p))

@cache
def tri(p,q,a,b):
    """n>=m>=0, n+a,m+b positive, summand (n+a)^(-p)(m+b)^(-q)."""
    B=max(1,b)
    h=D(p,q)-sum(H(p,m+1)/m**q for m in range(1,B))
    d=a-b
    return h+sum(strip(p,q,j,B) for j in range(d,1))-sum(
        strip(p,q,j,B) for j in range(1,d))

def one(p,a,c,stop):
    """Laurent coefficients of sum_{n>=0}(n+a+c*z)^(-p)."""
    if a==0: yield -p,R(1,c**p)
    for i in range(stop+1):
        yield i,(-c)**i*comb(p+i-1,i)*H(p+i,a)

def two(p,q,a,b,c,d,triangle,stop):
    """Two factors with shifts a+c*z, b+d*z. n>=m>=0 or a product."""
    if b==0:
        for i,x in one(p,a,c,stop+q):
            yield i-q,x/d**q
    if a==0:
        if triangle:
            if b>0:  # n=0 forces m=0
                for j in range(stop+p+1):
                    yield j-p,R((-d)**j*comb(q+j-1,j),c**p*b**(q+j))
        else:
            for j in range(stop+p+1):
                yield j-p,R((-d)**j*comb(q+j-1,j),c**p)*H(q+j,b)
    for i in range(stop+1):
        for j in range(stop-i+1):
            x=tri(p+i,q+j,a,b) if triangle else H(p+i,a)*H(q+j,b)
            yield i+j,(-c)**i*comb(p+i-1,i)*(-d)**j*comb(q+j-1,j)*x

def du(f): return f.diff(u)-t*f.diff(t)
def dv(f): return f.diff(v)-r*f.diff(r)
def op2(f): return s.expand(z**2*f-du(du(f)))
def op3(f):
    return s.expand(z**3*f-z*(du(du(f))+dv(dv(f))-du(dv(f)))+du(dv(du(f)-dv(f))))

def mseries(k,n):
    # m(kz)/m(z)^k
    y=[s.S.One]
    for i in range(1,n+1):
        y.append(s.expand(sum(2*(k**j-k)*Z(j)*y[i-j] for j in range(2,i+1,2))/i))
    return y


def transform(poly,k,h):
    """k! pi / (sin(k*pi*z) m(z)^k) times the integrated polynomial."""
    out={}
    for (i,j,a,b,l),coef in s.Poly(poly,u,v,t,r,z).terms():
        p,q=i+1,j+1
        fac0=coef*fac(i)*fac(j)*fac(k-1)
        def add(sign,items):
            for n,x in items:
                index=n+l-1
                if index<=h: out[index]=out.get(index,0)+fac0*sign*x
        stop=h-l+1
        if k==2:
            assert j==b==0
            add(1,one(p,a,1,stop))
            add(-1,one(p,a+1,-1,stop))
        else:
            add(1,two(p,q,a,b,2,1,True,stop))
            add(-1,two(p,q,a+1,b,-1,1,False,stop))
            add(1,two(q,p,b+2,a+1,-2,-1,True,stop))
    out={i:s.expand(x) for i,x in out.items()}
    assert not any(x for i,x in out.items() if i<0)
    m=mseries(k,h)
    return [s.expand(sum(m[j]*out.get(i-j,0) for j in range(i+1))) for i in range(h+1)]

def coeffs(h):
    b=1+u+t
    c=1+v+r
    e=1+u+v+t*r
    V=2*(u-v)+(3-t*r)*(t-r)
    F=b*c+e*(b+c)
    p=transform(op2(z**2*b/2),2,h)
    pair=transform(op2((z**2*(1-t)**2-z**4*b**2)/4),2,h)
    triple=transform(op3(z**3*(V+z*F)/3),3,h)
    ans=[]
    for i in range(h+1):
        x=s.expand(pair[i]+triple[i]-3*sum(p[j]*p[i-j] for j in range(i+1)))
        if i%2 or i==0: assert x==0,(i,x)
        if i==2: assert s.expand(x-Z(2)+R(3,2))==0
        if i==10: assert x.coeff(s.Symbol("D_5_3"))==R(384,5)
        ans.append(x)
    return ans

@cache
def double(p,q,prec):
    # Euler--Maclaurin on the tail of the inner sum, n >= M.
    with mp.workdps(prec+10):
        M=2*prec
        val=mp.mpf(0); inner=mp.mpf(0)
        for n in range(1,M):
            val+=inner/n**p
            inner+=mp.mpf(1)/n**q
        val+=mp.zeta(q)*mp.zeta(p,M)-mp.zeta(p+q-1,M)/(q-1)-mp.zeta(p+q,M)/2
        for k in range(1,prec//2+2):
            val-=mp.bernoulli(2*k)*mp.rf(q,2*k-1)*mp.zeta(p+q+2*k-1,M)/mp.factorial(2*k)
        return +val

def numeric(expr):
    syms=sorted(expr.free_symbols,key=str)
    def value(x):
        name=str(x)
        if name.startswith("Z"): return mp.zeta(int(name[1:]))
        _,p,q=name.split("_")
        return double(int(p),int(q),mp.mp.dps)
    return s.lambdify(syms,expr,"mpmath")(*map(value,syms))

def main(h):
    mp.mp.dps=50
    vals=coeffs(h)
    for i in range(2,h+1,2):
        print('h =',i,'theta =',mp.nstr(numeric(vals[i]),32))
        print(vals[i])
    print('D_5_3 =',mp.nstr(numeric(D(5,3)),32))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    main(int(argv[1]) if len(argv)>1 else 14)

