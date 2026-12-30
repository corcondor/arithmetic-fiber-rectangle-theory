"""Two isometric roots for the nonlinear deformation at p=41.
Run python3 -B slopes41.py from this directory. Python 3.10+.
"""
from pathlib import Path
from math import comb, factorial
from functools import cache
import sys
here=Path(__file__).resolve().parent
base=here.parent
if not (base/'eleventh').is_dir():
    base=base.parent/'finite'
sys.path[:0]=[str(base/'eleventh'),str(base/'thirteenth')]
from layers import f, kernel, U_series
from reductions import seed
p=41
q=p*p

@cache
def ingredients(T,e):
    loss=T+e
    modulus=p**(loss+2)
    b,k=seed(p,39+p*(e+2*T),modulus)
    return modulus,b,k

def sample(r,e,T,V,sigma):
    # Returns F_e(T,V) mod p^2 by the scaled reversed triangular equation.
    m=r+p*(e+2*T)
    assert 0<m<p*p
    modulus,b,k=ingredients(T,e)
    t=1+p*V
    K=[0]+[k[j]*pow(t,j-1,modulus)%modulus for j in range(1,m+1)]
    beta=[0]+[b[j]*pow(t,j-1,modulus)%modulus for j in range(1,m+1)]
    z=[1]
    pp=[p**j%modulus for j in range(e+2*T+1)]
    for j in range(1,m):
        v=sum(pp[(j-1)//p-i//p]*z[i]*K[j-i] for i in range(j))
        z.append(v*f(m-j)*pow(j if j%p else j//p,-1,modulus)%modulus)
    v=sum(pp[(m-1)//p-i//p]*z[i]*beta[m-i] for i in range(m))%modulus
    assert v%p**(T+e)==0
    return v//p**(T+e)*factorial(T)*pow(sigma,-T,q)%q

def invpoly(i,mod):
    # monomial coefficients of binom(x,i)
    a=[1]
    for k in range(i):
        a=[(x-k*y)*pow(k+1,-1,mod)%mod for x,y in zip([0]+a,a+[0])]
    return a

def interpolate(values,n):
    # triangular grid T+V <= n
    a=[[0]*(n+1) for _ in range(n+1)]
    for i in range(n+1):
        for j in range(n+1-i):
            d=sum((-1)**(i+j-u-v)*comb(i,u)*comb(j,v)*values[u,v]
                  for u in range(i+1) for v in range(j+1))%q
            for u,x in enumerate(invpoly(i,q)):
                for v,y in enumerate(invpoly(j,q)):
                    a[u][v]=(a[u][v]+x*y*d)%q
    return {(i,j):x for i,row in enumerate(a) for j,x in enumerate(row) if x}

def ev(pol,T,V):
    return sum(a*T**i*V**j for (i,j),a in pol.items())%q

def U(r,t):
    K=[0]+[k[j]*pow(t,j-1,q)%q for j in range(1,len(k))]
    return U_series(r,K,q)[0]

def check(r):
    u=U(r,1)
    d,d2,d3=[(u[j*p]-u[j])%p for j in (1,2,3)]
    assert d==0 and d2
    sigma=f(r)*d2*pow(2,-1,p)%p
    A=(f(r+p)*U(r+p,1)[p]-f(r)*u[p])//p%p
    D=f(r)*(U(r,1+p)[p]-u[p])//p%p
    B=(2*A+2*d3*pow(3*d2,-1,p))%p
    print('r, discrepancies, sigma, dN/dm, slope terms',r,d,d2,d3,sigma,A,B,D)
    for e in [0,1]:
        n=e+3
        vals={(i,j):sample(r,e,i,j,sigma) for i in range(n+1) for j in range(n+1-i)}
        poly=interpolate(vals,n)
        assert all(ev(poly,i,j)==v for (i,j),v in vals.items())
        assert all(sample(r,e,i,j,sigma)==ev(poly,i,j) for i,j in [(n+1,0),(0,n+1),(2,3)])
        print('offset',e,'terms (T degree,V degree,value mod 1681)',
              ' '.join(f'({i},{j},{a})' for (i,j),a in poly.items()))
        F={(i,j):a%p for (i,j),a in poly.items() if a%p}
        if e==0:
            C0=vals[0,0]%p
            assert C0 and F=={(0,0):C0}
        else:
            a,b,c=vals[0,0]%p,C0*B%p,C0*D%p
            assert b*c and F=={(0,0):a,(1,0):b,(0,1):c}
            g=-a*pow(b,-1,p)%p
            assert -c*pow(b,-1,p)%p==3
            # Substitute T=g+3V, then divide by p and solve for the next digit.
            h=[0]*5
            for (i,j),x in poly.items():
                for z in range(i+1):
                    h[z+j]+=x*comb(i,z)*g**(i-z)*3**z
            assert all(x%p==0 for x in h)
            H=[-(x//p)*pow(b,-1,p)%p for x in h]
            root=lambda V:(g+3*V+p*sum(x*V**j for j,x in enumerate(H)))%q
            assert all(ev(poly,root(V),V)==0 for V in range(q))
            assert root(0)=={22:155,38:1621}[r]
            print('F_1 mod 41, intercept, root correction low first',a,b,c,g,*H)
            print('root T(V) mod 1681 at V=0,1,2,3',*(root(V) for V in range(4)))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    k,_=kernel(3*p)
    initial_zeros=[r for r in range(1,p-1) if not sample(r,0,0,0,1)%p]
    mult_zeros=[r for r in range(1,p-1) if not (U(r,1)[p]-1)%p]
    assert initial_zeros==[] and mult_zeros==[22,38]
    print('initial zeros, multiplier zeros (1..39)',initial_zeros,mult_zeros)
    for r in mult_zeros:check(r)
