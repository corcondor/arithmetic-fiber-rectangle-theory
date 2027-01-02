"""Optional symbolic verification of the three identities. Requires SymPy."""
from mixed import G,H,F,C,prod
import sympy as S
s,L=S.symbols("s L")
def ff(x,n):
    return (S.Integer(1)*prod(x-i for i in range(n))) if n>=0 else S.Integer(1)/prod(x+i for i in range(1,1-n))
def tab(a,l,vec,show=False):
    z=S.Integer(0)
    for c,p,t,d,k,e,j in vec:
        if k+e<l or (k+e-l)%2 or e>l: continue
        u=(k+e-l)//2
        # n=s-a, R-2n=s-3+2*a, exponent on p L-eta
        eta=e+d-p
        scale=ff(s-1,2-2*a-eta)/ff(s+L-1,2-2*a)
        factor=S.Rational(c)*2**(l-e)*(-1)**a*F(e)*F(k)*C(l,e)/F(u)
        factor*=ff(s-L,a+l+u-e)/ff(s,l+a)
        factor*=ff(L-e-d+j-1,j-1)/F(j-1)
        factor*=ff(2*L,2*(e+d-j)+t+1)/ff(2*s-1,2*(a+d+e-j)+k+t)
        term=scale*factor
        if show:print((c,p,t,d,k,e,j),term)
        z+=term
    return S.factor(z)
def ratios():
    return [tab(1,2,G),tab(0,2,H),tab(0,4,H)]

def solve(A,D):
    u=S.factor(A*D)
    print('scaled',u)
    terms=[]
    for a in [S.Rational(1,2),s-1,s-2]:
        c=S.factor(S.cancel(u*(L+a)).subs(L,-a))
        terms.append(c)
        u=S.cancel(u-c/(L+a))
    b=S.Poly(u,L)
    assert b.degree()<=4
    p=[S.factor(b.nth(i)) for i in range(5)]
    print(p,terms)
    wt=[1,1,2-s**2,7-6*s**2,-1/(s**2-S.Rational(1,4)),-1/((s-1)*(2*s-1)),-1/((s-1)*(2*s-3))]
    t=S.factor(-s*sum(v*w for v,w in zip(p[1:]+terms,wt))/D)
    return t
d=s*(s-2)*(s-1)**2*(2*s-1)
A,B,C=ratios()
y=solve(A,8*d)
z=solve(B,d*(2*s-3))
v=solve(C,d*(2*s-3)*(s-3)*(s-2))
print('CHECK',y,z,v)
expect=2/((2*s-1)*(s-2))
assert S.factor(y-expect)==0
assert S.factor(z+expect*2*(3*s-8)/((s-1)*(2*s-3)))==0
assert S.factor(v+expect*24*(s-3)/((s-2)*(s-1)*(2*s-3)))==0
print("PASS")