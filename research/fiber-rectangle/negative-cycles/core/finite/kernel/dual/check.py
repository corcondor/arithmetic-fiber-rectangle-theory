"""Recheck the operator, reflection of the discrepancies and the resonance identities.
Python 3.10+, SymPy. Run inside the supplied directory tree without -O.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys
import sympy as s
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"weights"))
from classify import terms

if not __debug__:
    raise RuntimeError("Enable assertions")


def series(a, b, N):
    n, h, u = a-1, (a+1)//2, (b-a-2)//2
    X = [0, 1]
    for j in range(2, N+1):
        X.append(sum((i-h*(j-i))*(j-i)**n*X[i]*X[j-i]
                     for i in range(1, j))*Q(1, j-1))

    def step(F, m):
        return [(j-m)*F[j]+sum(F[i]*X[j-i]*
                ((h*i+u*(j-i))*j**n-(i+u*(j-i))*(j-i)**n)
                for i in range(1,j)) for j in range(N+1)]

    def V(d):
        return [i**d*x for i, x in enumerate(X)]
    if b == a or (a,b)==(3,11):
        assert not any(step(V(n if b == a else 4), 1))
    F = V(b-1)
    for m in range(1,N+1):
        data = terms((), (n,)*(m-1))
        assert F[m]*4**(m-1)==sum(c*i**(b-1)*(b-1)**j
                                  for (i,j),c in data.items())
        F = step(F, m)


def algebra():
    Z,Y,t,z,w = s.symbols("Z Y t z w")
    h = t+1
    u = t*(z-1)/(Z-1)-h
    C = (2*t+1)*Z+t-1
    R = C*(Z-1)*(w-1)-(Y-1)*(z-1)*(h*Z+t*z+t-1)
    R1 = C*w-((2*h+u)*z+h+2*u)*Y+(2+u)*z+(1+2*u)*Z
    assert s.cancel(R1*(Z-1)-R)==0
    assert s.expand(R.subs({z:2*Z,w:3*Y})-Y*(Z**2-(2*t+3)*Z-2*t+2)
                    -(4*t+1)*Z**2+Z)==0
    assert s.expand(R.subs({z:4*Z,w:9*Y})-Y*((5-2*t)*Z**2-(8*t+13)*Z-8*t+8)
                    -(18*t+3)*Z**2+3*Z)==0
    r,v,k = s.symbols("r v k")
    F = s.Function("F")(r)

    def D(f):
        return v/(2*t)*s.diff(f,t)+t*r*s.diff(f,v)
    def T(f):
        return D(f)+s.diff(f,r)/(2*t)+s.diff(f,v)
    def P(f, A=T):
        return s.expand(2*A(A(t**2*A(f)))-t*r*A(f))
    sub = {k:v*v-4*r*t**3/3}
    want = -k**2/(4*t**3)+19*r*k/3+125*r**2*t**3/9
    assert s.expand(P(t*v,D)-want.subs(sub))==0
    assert s.expand(P(r*r/2)+r*r/2-T(T(1+t*r)))==0
    assert s.expand(P(F)-(1/(2*t)-v*v/(4*t**3))*F.diff(r)
                    -v*F.diff(r,2)/(4*t*t)-F.diff(r,3)/(4*t))==0
    assert s.expand(D(sub[k]))==0
    g = s.Function("g")(r,k)
    M = g.diff(r)/(2*t)-2*t*t*g.diff(k)/3
    assert s.expand(2*D(D(t*t*M))-t*r*M+v*v*g.diff(r)/(4*t**3)
                    +(8*v*v/3+2*r*t**3)*g.diff(k))==0


def data(N):
    w, v = [0,1], [0,1]
    for j in range(2,N+1):
        w.append(sum((1-2*i)*v[i]*w[j-i] for i in range(1,j)))
        v.append(sum(i*w[i]*w[j+1-i] for i in range(1,j+1)))
    def T(f):
        return [sum(i*f[i]*w[j+1-i] for i in range(1,j+1))
                for j in range(N+1)]
    ww = [sum(w[i]*w[j-i] for i in range(1,j)) for j in range(N+2)]
    K = [0]+[sum(ww[i]*w[j+2-i] for i in range(2,j+2)) for j in range(1,N+1)]
    return T(T(v)), K


def verify(p):
    N = 3*p+2
    B,K = data(N)
    def mul(a,b,i):
        return sum(a[j]*b[i-j] for j in range(i+1))%p
    def uv(a,r):
        A = 2*r*(r+1)*(r+a)%p
        c,d = -2*(3*r*r+2*(1+a)*r+a), 2*(3*r+1+a)
        U,G,D = [0],[1],[0]
        for i in range(1,N+1):
            U.append(sum(K[j]*G[i-j] for j in range(1,i+1))%p)
            D.append((i*U[i]+A*mul(U,U,i))%p)
            DD = (i*D[i]+A*mul(U,D,i))%p
            G.append((c*U[i]+d*D[i]-2*DD)%p)
        return A,U,G,D
    def prod(a,b):
        return [mul(a,b,i) for i in range(N+1)]
    def add(*terms):
        return [sum(c*f[i] for c,f in terms)%p for i in range(N+1)]
    for a in range(p):
        for r in range(p):
            A,U,G,DU = uv(a,r)
            neg,V,_,DV = uv(1-a,-1-r)
            assert (A+neg)%p==0
            I = add((2*(3*r+1+a),prod(U,V)), (-2,prod(V,DU)),(2,prod(U,DV)))
            for j in (1,2,3):
                assert (U[j*p]-U[j]-V[j*p]+V[j]+(not A)*j*I[j])%p==0
            if r==1:
                E = [1]
                for i in range(1,p):
                    E.append(A*sum(U[j]*E[i-j] for j in range(1,i+1))*pow(i,-1,p)%p)
                db = [j*v for j,v in enumerate(B)]
                W = prod(U,db)
                m = sum(E[j]*W[p+1-j] for j in range(p))
                assert (2*(1+a)*(U[p]-U[1])-(2*a-3)*m)%p==0
            if a==0 and r in (1,2):
                # beta_j are p-integral, computed over Q before reduction.
                def red(x):
                    return x.numerator*pow(x.denominator,-1,p)%p
                def step(v,j):
                    return add((1,[(i-j)*b for i,b in enumerate(v)]),
                               (1,prod(K,[2*i*i*(i+1)*b for i,b in enumerate(v)])))
                beta = [red(Q(b,i+1)) for i,b in enumerate(B)]
                if r==2:
                    beta = step(beta,1)
                def R(v):
                    return add((1,[(i-r)*b for i,b in enumerate(v)]),(A,prod(U,v)))
                b = prod(G,step(beta,r))
                v = b
                for _ in range(p-1):
                    v = R(v)
                d = [(i-r)*b for i,b in enumerate(beta)]
                H = add((1,beta),(1,prod(add((6*r+2,U),(-2,DU)),d)),
                        (2,prod(U,[(i-r)*b for i,b in enumerate(d)])))
                Gamma = [0]*(N+1)
                for j in range(1,N//p+1):
                    Gamma[j*p] = -A*(U[j*p]-U[j])
                assert not any(add((1,b),(-1,v),(1,prod(Gamma,H))))


if __name__=="__main__":
    algebra()
    print("symbolic cubic obstruction, highest weight and resonance OK")
    for a in (3,5,7,9,11):
        for b in (3,5,7,9,11,13):
            series(a,b,7)
    print("Euler operators vs independent interval recursion OK")
    for p in (5,7,11,13):
        verify(p)
        print("p =",p,"reflection, mixed coefficient, both curvature rows OK")
