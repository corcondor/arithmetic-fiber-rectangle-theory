"""Formal weight-eight depth-two projection of the second correction.
SymPy only. No assertion on independence of actual real periods.
The quotient sets products and depth-one values to zero and uses depth-two
shuffle/stuffle relations, with Z_1 the regularized first-index-one value.
"""
from math import comb, factorial
import sympy as S
z, a, b, t, u = S.symbols('z a b t u')
def da(q): return q.diff(a) - t*q.diff(t)
def db(q): return q.diff(b) - u*q.diff(u)

def kernel():
    # t=exp(-a), u=exp(-b), where a,b are successive gaps.
    ka,kb,kab=a+1+t,b+1+u,a+b+1+t*u
    W=ka*kb+kab*(ka+kb)
    V=2*(a-b)+(t-u)*(3-t*u)
    Q=z**3*V+z**4*W
    # Formal transpose of the three derivatives in the logistic density.
    G=z*Q-da(Q)+db(Q)
    G=z*G-db(G)
    G=z*G+da(G)
    # Integral shifts in the two summation indices give only one-dimensional strips.
    return S.Poly(G.subs({t:1,u:1}),a,b)

def double_shuffle(w):
    Z=S.symbols('Z0:'+str(w))
    equations=[Z[0],Z[1],Z[w-1]]
    for p in range(2,w-1):
        q=w-p
        equations.append(Z[p]+Z[q])
        equations.append(sum(comb(q+i-1,i)*Z[q+i] for i in range(p))
                        +sum(comb(p+i-1,i)*Z[p+i] for i in range(q)))
    return Z,S.linsolve(equations,Z)

def project(w):
    Z,sols=double_shuffle(w)
    h=next(iter(sols))
    ans=0
    for (p,q),coeff in kernel().terms():
        pref=S.Rational(2*factorial(p)*factorial(q),3)*coeff/z
        for r in range(p+1,w-q):
            s=w-r
            part1=(-2*z)**(r-p-1)*(-z)**(s-q-1)*h[r]
            part2=z**(r-p-1)*(2*z)**(s-q-1)*h[s]
            ans+=pref*comb(r-1,p)*comb(s-1,q)*(part1+part2)
    return h,S.expand(ans)

if __name__=='__main__':
    print('Projected bulk polynomial:',kernel().as_expr())
    for w in (4,6,8,10,12):
        h,c=project(w)
        print(w, h[1:], c)
        if w==8:
            assert S.expand(c+192*z**10*h[6])==0
            assert S.expand(c-S.Rational(384,5)*z**10*h[5])==0
            print('Normalized h=10 sparse ratio:', S.cancel(c*(-20)/24/h[5]/z**10),'times zeta(5,3)')
