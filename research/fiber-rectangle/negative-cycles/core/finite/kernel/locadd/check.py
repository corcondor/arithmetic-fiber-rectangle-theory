"""Symbolic checks of the two local monodromies. Python 3.10+, SymPy."""
import sympy as s

if not __debug__:
    raise RuntimeError("Keep assertions enabled")

t,v,r,a,z,m,rho,w = s.symbols("t v r a z m rho w")
Y = s.Function("Y")(r)
V = 1+t*r


def d(f):
    return f.diff(r)+v*f.diff(t)+(2*t+2*r*t**2)*f.diff(v)


def T(f):
    return d(f)/(2*t)


def D(f):
    return t**2*T(f)/v


def Q(f):
    return T(v**2*T(f))/v


lhs = 4*t*(D(Y)+2*Q(D(Y)+a*Y)-(m+z)*Y)
rhs = (Y.diff(r,3)+(1+2*a)*v/t*Y.diff(r,2)
       +(2-(1+2*a)*v**2/t**2+8*a*V)*Y.diff(r)-4*t*(m+z)*Y)
assert s.cancel(lhs-rhs)==0
f = (3*(-2)+2)*rho+(1+2*a)*(-2)-4*(m+z)
assert s.expand(f.subs(rho,-m-s.Rational(1,2)-a-z))==0
ind = w*(w-1)*(w-2)+(1+2*a)*(w*(w-1)-w)
assert s.expand(ind-w*(w-2)*(w+2*a))==0
print("operator, exponential power, second indicial polynomial OK")

H = s.Matrix(3,3,s.symbols("h:9"))
E = s.eye(3)
X,Z = s.zeros(3),s.zeros(3)
X[0,2] = Z[2,2] = 1
D0 = s.diag(2,s.Rational(1,2),1)
g0 = lambda b: E+b*X
g1 = lambda b: -2*b*Z-b**2*X
J = (H-g0(2)*H*g0(-2)
     +(D0*g1(1)*D0.inv()-g1(2))*g0(-2))
assert s.expand(J.trace())==2 and J[1,1]==0
print("second-branch conjugation, arbitrary first-order lift OK")


def check_rank(N,order):
    basis = [(i,j) for i in range(N) for j in range(N-i)]
    def shift(u,v):
        return s.Matrix([[int((i+u,j+v)==row) for i,j in basis] for row in basis])
    A,B = shift(1,0),shift(0,1)
    n = len(basis)
    M = s.diag(B,-(B+A)/2,-(B+A)/2,s.zeros(n))
    M[:n,3*n:] = A**order
    for j in range(1,N+1):
        assert (M**j).rank()==3*(N-j+1)*(N-j)//2+max(0,N-j+1-order)
    assert (M**N==s.zeros(4*n))==(order>0)
    assert M**(N+1)==s.zeros(4*n)


for N in (1,2,4):
    for order in range(N+1):
        check_rank(N,order)
print("rank examples on the bivariate ring, including vanishing jets OK")
