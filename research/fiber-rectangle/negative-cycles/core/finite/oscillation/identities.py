"""Independent exact algebra checks. Needs SymPy 1.14. No L_m scan."""
import sympy as s
if not __debug__:
    raise RuntimeError("Enable assertions")
u,r,v=s.symbols('u r v')
g=s.symbols('g0:5')
def Du(f):
    return s.diff(f,u)+v*s.diff(f,r)+2*r*(1-u*r)*s.diff(f,v)+sum(g[j+1]*s.diff(f,g[j]) for j in range(4))
def dx(f):
    return Du(f)/(2*r*v)
def T(f):
    return -v*dx(f)
P=r**2*dx(g[0])+2*dx(-v**3*dx(r**2*dx(g[0])))
assert s.cancel(-4*r*P-g[3]-v/r*g[2]-(2-(v/r)**2)*g[1])==0
B=s.cancel(T(T(T(-v))))
assert s.cancel(B-(u*v**2/r-v-2*u*r*(1-u*r))/(4*r**2))==0
print("P in u and cubic pole identity: exact")
w,h,h1,h2=s.symbols('w h h1 h2')
def dq(f):
    return h*w*s.diff(f,w)+h1*s.diff(f,h)+h2*s.diff(f,h1)+sum(g[j+1]*s.diff(f,g[j]) for j in range(4))
def delta(f):
    return w*dq(f)
f=g[0]/w**2
expr=s.cancel((delta(delta(delta(f)))+3*w*h*delta(delta(f))+(2-9*w**2*h**2)*delta(f))/w)
assert s.cancel(expr-g[3]-(-16*h**2-5*h1+2/w**2)*g[1]-(24*h**3-2*h2-2*h*h1-4*h/w**2)*g[0])==0
print('Conjugated operator: exact')
Y=s.symbols('Y')
E=lambda f:s.Rational(3,4)*Y*s.diff(f,Y)
H=s.Rational(1,4)+s.Rational(3,20)*Y**2
u2=s.Rational(9,16)*Y**2
H1=E(H)-H
H2=E(H1)-2*H1
A=s.expand(-16*H**2-5*H1+2*u2)
B0=s.expand(24*H**3-2*H2-2*H*H1-4*H*u2)
assert A.coeff(Y,2)==-s.Rational(9,20) and B0.coeff(Y,2)==s.Rational(9,40)
n,X=s.symbols('n X')
lam=27*(n+s.Rational(3,4))**2*(n+s.Rational(5,4))
rhs=(1-2/(4*n+3))**2*(1-2/(4*n+5))*X-(A.coeff(Y,2)*(-3*n-s.Rational(7,4))+B0.coeff(Y,2))/lam
assert s.cancel(rhs*(4*n+3)*(4*n+5)-(4*n+1)**2*X+s.Rational(4,5))==0
sol=-s.Rational(2,5)/(4*n+1)
assert s.cancel(sol.subs(n,n+1)-rhs.subs(X,sol))==0
print("Second Puiseux coefficient recurrence and particular solution: exact")
t,y=s.symbols('t y')
x=(1+y)/t**2
z=s.sqrt(2)*x/t
for diff in (z**2-x**3-x,s.diff(x,t)-2*t**3*s.diff(x,y)/y+s.sqrt(2)*z/y):
    assert s.rem(s.cancel(diff).as_numer_denom()[0],y**2+t**4-1,y)==0
print('Map to V^2=X^3+X and pullback of differential: exact')
