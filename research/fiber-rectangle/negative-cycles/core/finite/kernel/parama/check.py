"""Finite-field certificates and symbolic identities. Python 3.10+ and SymPy."""
import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")


def value(m, a, p):
    w,v = [0,1],[0,1]
    for i in range(2,m+1):
        w.append(sum((1-2*j)*w[i-j]*v[j] for j in range(1,i))%p)
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1,i+1))%p)
    def T(f):
        return [sum(j*w[i+1-j]*f[j] for j in range(1,i+1))%p for i in range(m+1)]
    f = T(T(v))
    sq = [sum(w[j]*w[k-j] for j in range(1,k))%p for k in range(m+2)]
    K = [sum(w[j]*sq[k+2-j] for j in range(1,k+1))%p for k in range(m+1)]
    for d in range(1,m):
        f = [((n-d)*f[n]+2*(n+1)*sum(j*(j+a)*f[j]*K[n-j] for j in range(1,n)))%p
             for n in range(m+1)]
    return f[m]


def roots(m,p):
    return [a for a in range(p) if not value(m,a,p)]


def symbol():
    t,v,r,k,a,e = sp.symbols("t v r k a e")
    F = sp.Function("F")(r,k)
    def T(g):
        return (v*g.diff(t)+2*r*t**2*g.diff(v)
                +e*(g.diff(r)-4*t**3*g.diff(k)/3)+e**2*2*t*g.diff(v))/(2*t)
    def P(g):
        return sp.expand(2*T(T(t**2*T(g)))-r*t*T(g)
                         +2*a*(v*T(T(g))+2*(r*t+e**2)*T(g)))
    M = P(t*v).coeff(e,0)
    N = P(F).coeff(e,1)
    def reduce(g):
        return sp.expand(g.subs(v**2,k+4*r*t**3/3))
    M,N = reduce(M),reduce(N)
    assert sp.expand(M.coeff(t,-3)+(1+2*a)*k**2/4)==0
    assert sp.expand(M.coeff(t,3)-25*(5+4*a)*r**2/9)==0
    assert sp.expand(N.coeff(t,-3)+(1+2*a)*k*F.diff(r)/4)==0
    assert sp.expand(N.coeff(t,3)+10*(5+4*a)*r*F.diff(k)/9)==0
    print("weighted terms of affine pencil OK")


if __name__=="__main__":
    symbol()
    for m,p in [(13,19),(29,47)]:
        q=(p+3)//2
        assert roots(m,p)==[q]
        c=sum(value(m,a,p)*pow(q-a,-1,p) for a in range(p) if a!=q)%p
        assert c in (4,36) and c!=0
        print(m,p,q,c)
    from math import factorial
    for r,e,M,expected in [(13,1,49,[10,48,23]),(29,2,343,[89,339,197])]:
        for k,z in enumerate(expected):
            m=r+49*k
            den=factorial(m-1)*(m+1)*7//(7**k*factorial(k))
            pp=1
            while den%7==0:
                den//=7
                pp*=7
            shift=7**e*z
            assert value(m,shift,pp*M)==0
        print(r,M,expected,(expected[2]-2*expected[1]+expected[0])%M)
