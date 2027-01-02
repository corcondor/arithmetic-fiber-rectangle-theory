"""Exact finite identities and numerical checks of analytic formulas."""
from itertools import product, combinations
from functools import lru_cache
from math import prod, factorial, comb
from fractions import Fraction as F
from collections import Counter
import mpmath as m
import sympy as sy
if not __debug__: raise RuntimeError("Run without -O")
m.mp.dps=70
def near(a,b):
    assert abs(a-b)<m.mpf('1e-53')*max(1,abs(a),abs(b)), (a,b)
def th(x,t=1):
    return m.jtheta(3,m.pi*x,m.exp(-m.pi*t))
def ratio(x,t=1):
    return th(x,t)/th(0,t)
r,S,A,B=map(ratio,[.5,.25,.125,.375])
near(r,2**(-m.mpf(1)/4))
near(S**4,r*(1+r*r)/2)
near((A*B)**2,r*S*(1+r)/2)
near((A/B)**2,(1+r**2-r+(1-r)*m.sqrt(1+r**2))/r)
def cols(sign):
    return [v for v in product([-1,1],repeat=4) if prod(v)==sign]+[(-1,)*4]
def histogram(t,sign,l=11):
    s=(1,1,-1,-1)
    indices=[sum(a==b for a,b in zip(s,v)) for v in cols(sign)]
    y=[m.log(prod(ratio(m.mpf(i*k)/l,t) for i in indices)) for k in range(l)]
    d=(l-1)//2
    cos=lambda k,i: m.cospi(m.mpf(2*k*i)/l)
    Q=m.exp(-m.pi*t)
    dk=lambda k: 2*(-1)**(k-1)*Q**k/(k*(1-Q**(2*k)))
    C=m.matrix([[sum(dk(k)*(cos(k*j,i)-1) for k in range(1,54))
                 for i in range(1,d+1)] for j in range(1,d+1)])
    sol=m.lu_solve(C,m.matrix(y[1:d+1]))
    for u in sol:near(u,m.nint(u))
    counts=[int(m.nint(u)) for u in sol]
    counts=[len(indices)-sum(counts)]+counts
    assert counts==[indices.count(i) for i in range(d+1)]
    if t==1:
        val=prod(ratio(m.mpf(i-1)/8) for i in indices)
        near(val,A**8*B if sign==1 else A*S**4)
        print('P(1/8,1/8) sign',sign, m.nstr(val,24))
    return tuple(counts)
def gamma(counts):
    N=sum(counts)
    @lru_cache(None)
    def dp(state):
        k=sum(state)
        if k==0:return F(1)
        w=sum(n*dp(state[:i]+(n-1,)+state[i+1:]) for i,n in enumerate(state) if n)
        return w if k==N else w/(2*(k*(N-k)+sum((2*i-4)*n for i,n in enumerate(state))))
    return dp(counts)
gs=[]
for sign in (1,-1):
    h=histogram(1,sign)
    assert h==histogram(m.sqrt(2),sign)
    gs.append(gamma(h))
    print('Recovered charge multiplicities, gamma',h,gs[-1])
assert gs[0]-gs[1]==F(1111311706387,12888438571008000000)
print('Delta gamma/A',(gs[0]-gs[1])*2**8*factorial(8)/9)
for t in (m.mpf(1),m.sqrt(2),m.mpf('.81')+m.mpf('.22')*1j):
    logR=lambda x:2*m.log(ratio(2*x/(2j*m.pi),t))-8*m.log(ratio(x/(2j*m.pi),t))
    a=m.diff(logR,0,4)/24
    b=m.diff(logR,0,6)/720
    x=m.jtheta(2,0,m.exp(-m.pi*t))**4
    y=m.jtheta(4,0,m.exp(-m.pi*t))**4
    near(a,x*y/8);near(b,x*y*(y-x)/48)
    L=x/(x+y)
    u=9*b*b/(2*a**3)
    J=256*(1-L+L**2)**3/(L*(1-L))**2
    near(256*(u+3)**3/(u+4),J)
    H=256*(1-L)/L**2
    near(J,(H+256)**3/H**2)
    near(H,m.exp(2*m.pi*t)*prod((1+m.exp(-2*m.pi*t*i))**(-24) for i in range(1,37)))
    if t==1:near(H,512);near(J,1728)
    if t==m.sqrt(2):
        near(H,3584+2560*m.sqrt(2));near(J,8000)
        near((H+16)**3/H,26125000+18473000*m.sqrt(2))
    print('j',m.nstr(J,22))
def thermal(sign):
    T=cols(sign)
    def edge(i,j):return -1 if j<4 else 1 if i>=4 else T[j-4][i]
    edges=[(i,j,edge(i,j)) for i,j in combinations(range(13),2)]
    return Counter(sum(s[i]*s[j]!=a for i,j,a in edges) for s in product([1,-1],repeat=13))
Y,u,X=sy.symbols('Y u X')
f=u**7+7*u**6+4*u**5+5*u**4-u**2+u-1
plus,minus=map(thermal,[1,-1])
delta=sum((plus[d]-minus[d])*Y**d for d in range(79))
assert sy.expand(delta+2*Y**24*(1-Y**2)**6*(Y**2+1)*(Y**2+2)*f.subs(u,Y**2))==0
def W6(counts):
    return sum(n*sum((-1)**j*comb(d,j)*comb(78-d,6-j) for j in range(7)) for d,n in counts.items())//8192
assert W6(plus)-W6(minus)==-96
print('W6',W6(plus),W6(minus),'[Q^6] delta edge',64*(W6(plus)-W6(minus)))
P=sy.Poly(sy.resultant(f,X*(1-u**2)**2*u**4-256*(1-u**2+u**4)**3,u)/4096,X,domain='ZZ')
assert P.is_monic and P.degree()==7
print(P.as_expr())
for p,ds in [(3,[7]),(7,[2,5])]:
    factors=P.set_modulus(p).factor_list()[1]
    assert sorted(z.degree() for z,e in factors if e==1)==ds
    print('mod',p,[(str(z.as_expr()),e)for z,e in factors])
u0=m.findroot(sy.lambdify(u,f,'mpmath'),.5)
print('K*, j*',m.nstr(-m.log(u0)/4,24),m.nstr(256*(1-u0**2+u0**4)**3/((1-u0**2)**2*u0**4),24))
print('PASS')
# Alternating finite differences (exact integers)
for a in range(2,11):
    h=2*a
    def B(t):return factorial(h-2)*(comb(t,2)+comb(h-t,2))
    def M(d):return sum((-1)**t*comb(h,t)*comb(B(t),d) for t in range(h+1))
    assert all(M(d)==0 for d in range(a))
    assert M(a)==factorial(h)*factorial(h-2)**a//factorial(a)
    b=2**(h-1)*factorial(h-1)*factorial(a-1)
    assert M(a)*2**(h-2)*factorial(a-1)**2==b*factorial(h-2)**a
    if a<=4:print('h, delta M, delta b, ratio',h,M(a),b,F(M(a),b))
print('Finite differences h=4,6,...,20 PASS')
