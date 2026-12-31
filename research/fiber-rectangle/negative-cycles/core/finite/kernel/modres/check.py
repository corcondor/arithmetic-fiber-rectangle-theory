"""Local examples and exact identities from the two notes. Python 3.10+ and SymPy."""
from fractions import Fraction as Q
from math import factorial
import sympy as S

if not __debug__:
    raise RuntimeError("Enable assertions")


def check_operator():
    t,r,v,a,s = S.symbols("t r v a s")
    def T(f):
        return v/(2*t)*f.diff(t)+(1+t*r)*f.diff(v)+f.diff(r)/(2*t)
    def D(f):
        return t**2*T(f)/v
    def Qop(f):
        return T(v**2*T(f))/v
    def op(f,a):
        return D(f)+2*Qop(D(f)+a*f)
    def norm(f,a):
        return T(f)+2*t**2*T(T(T(f)))+(4+2*a)*v*T(T(f))+(1+4*a)*(1+t*r)*T(f)
    def g(a):
        return 1+(s-1)*(1-4*a*(a-1)/3)
    assert S.expand(g(1-a)-g(a))==0
    assert g(S.Rational(3,2))==g(-S.Rational(1,2))==1 and g(S.Integer(0))==s
    J=S.Function('J')(t,v,r)
    assert S.expand(op(J,a)-norm(J,a))==0
    V=T(v)
    B=T(T(V))
    assert S.expand(norm(V,-S.Rational(1,2))-V)==0
    assert S.expand(norm(B,S.Rational(3,2))-B)==0
    z=S.symbols("z")
    f=S.sqrt(1+z*z)*S.asinh(z)
    assert S.simplify((1+z*z)*f.diff(z)-z*f-1-z*z)==0
    print("operator in t,v,r, both exceptional derivatives and odd-power recursion OK")


def check_chi():
    def chi(x,p):
        return (pow(x,(p-1)//2,p)+1)%p-1
    assert all((chi(x,167),chi(x,193))==(-1,1) for x in (-1,-2,-3))
    assert all(chi(x,167)*chi(x,193)==1 for x in (2,3,5,7,13))
    print("quadratic character and excluded primes OK")


def check_data():
    w,v=[0,1],[0,1]
    for i in range(2,50):
        w.append(sum((1-2*j)*v[j]*w[i-j] for j in range(1,i)))
        v.append(sum(j*w[j]*w[i+1-j] for j in range(1,i+1)))
    def T(g):
        return [sum(w[i+1-j]*j*g[j] for j in range(1,i+1)) for i in range(50)]
    B=T(T(v))
    K=[0]+[sum(w[i]*w[j]*w[n+2-i-j] for i in range(1,n+1) for j in range(1,n+2-i))
           for n in range(1,50)]
    def L13(t):
        # Undoing x -> t*x in the deformation leaves s=1/t.
        b=[0]+[B[i]*t**(i-1) for i in range(1,14)]
        for m in range(1,13):
            b=[(i-m)*b[i]+2*(i+1)*sum(j*j*b[j]*K[i-j]*t**(i-j-1)
                                       for j in range(1,i)) for i in range(14)]
        return b[13]*4**12
    assert L13(1)!=0
    def red(a):
        return a.numerator*pow(a.denominator,-1,7)%7
    row=[red(Q(L13(1+7*z),4**12*factorial(12)*14*7)) for z in range(7)]
    assert row==[(1+5*z)%7 for z in range(7)]
    print("13: normalized values at t=1+7z",row)
    for m,goal in [(13,4),(29,6)]:
        A=2*m*m*(m+1)
        G,U,d=[1],[0],[0]
        for i in range(1,50):
            U.append(sum(K[j]*G[i-j] for j in range(1,i+1))%49)
            d.append((i*U[i]+A*sum(U[j]*U[i-j] for j in range(1,i)))%49)
            dd=(i*d[i]+A*sum(U[j]*d[i-j] for j in range(1,i)))%49
            G.append((-2*((3*m*m+2*m)*U[i]-(3*m+1)*d[i]+dd))%49)
        assert A*(U[49]-U[7])%49==7*goal
        print("m =",m,"c_1 mod 7 =",goal)


if __name__=="__main__":
    check_operator()
    check_chi()
    check_data()
