"""Exact checks for the short-difference and plane estimates in E.30.
Use python -B src/eighth.py [--quick]. No external modules required.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, gcd, prod
from random import Random
import sys

from triples import cross, dot, det, scale

if not __debug__:
    raise RuntimeError("enable assertions")


def mul(a,b):
    return tuple(x*y for x,y in zip(a,b))


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))


def divide(a,g):
    assert g and all(t%g==0 for t in a)
    return tuple(t//g for t in a)


def average(a):
    return F(sum(a),len(a))


def slope(s,t,q):
    g=gcd(*s)
    a=divide(s,g)
    b=cross(a,q)
    delta=dot(b,t)
    E=det(scale(2,mul(mul(s,t),a)),t,a)
    e=tuple((2*a[i]*(s[(i+1)%3]**2-s[(i-1)%3]**2))//g for i in range(3))
    assert all(e)
    assert delta==det(q,t,a)
    assert E==sum(e[i]*t[(i+1)%3]*t[(i-1)%3] for i in range(3))
    return a,b,delta,E,e


def verify_sums(bound):
    # The average over t_1 includes exceptional lines as well as gcd>1.
    z=Counter()
    axis=range(-bound,bound+1)
    for s in [(1,2,3),(-2,1,4),(4,-2,6),(6,10,14),(1,3,-5)]:
        for q in [(1,0,0),(-3,2,1),(1,2,0),(-3,4,7),(-2,1,-4),(2,-3,1)]:
            if cross(s,q)[0]==0:continue
            for t2,t3 in product(axis,repeat=2):
                a,b,_,_,e=slope(s,(0,t2,t3),q)
                u=e[1]*t3+e[2]*t2
                R=b[0]*e[0]*t2*t3-u*(b[1]*t2+b[2]*t3)
                z['exceptional slices']+=R==0
                step=0
                deltas=set()
                for t1 in axis:
                    t=(t1,t2,t3)
                    _,_,d,E,_=slope(s,t,q)
                    assert b[0]*E-u*d==R and d not in deltas
                    deltas.add(d)
                    if not d:continue
                    high=gcd(d,E)
                    assert R%high==0
                    z['gcd over one']+=high>1
                    z['rows']+=1
                    N=det(scale(2,mul(mul(s,t),q)),t,a)
                    valid=[]
                    for j in range(-4,5):
                        q2=plus(q,scale(j,a))
                        assert det(q2,t,a)==d
                        v=det(scale(2,mul(mul(s,t),q2)),t,a)
                        assert v==N+j*E
                        if v%d==0:valid.append(j)
                    assert all(y-x==abs(d)//high for x,y in zip(valid,valid[1:]))
                    assert (not valid or N%high==0)
                    step+=F(high,abs(d))
                if R:
                    m=max(map(abs,deltas))
                    limit=2*sum(F(1,i) for i in range(1,m+1))*sum(1 for j in range(1,m+1) if R%j==0)
                    assert step<=limit
    assert all(z.values()) and z['exceptional slices']>0
    print("divisibility",sorted(z.items()))


def genuine_shifts(cap,r):
    z=Counter()
    for L in range(1,cap+1):
        for D in range(-cap,cap+1):
            if not D:continue
            for W in range(1,cap+1):
                rows=[]
                for s in range(1,r+1):
                    if D==2*s*s or L*D==2*s*s*W:continue
                    for t in range(-r,r+1):
                        if not t or L==2*s*t or L*W==2*t*t*D:continue
                        q,m=divmod(t*D-s*W,L-2*s*t)
                        if m or not q or q%2:continue
                        assert (L*D-2*s*s*W)%(L-2*s*t)==0
                        rows.append((s,t,q))
                for row in combinations(rows,3):
                    s,t,q=zip(*row)
                    if len(set(s))!=3:continue
                    a,b,d,E,e=slope(s,t,q)
                    if not d:
                        z['dependent']+=1
                        continue
                    z["independent"]+=1
                    z["nonprimitive"]+=gcd(*s)>1
                    z["vanishing slope"]+=not E
                    assert det(scale(2,mul(mul(s,t),q)),t,a)==d*L
    assert z["independent"] and z["dependent"]
    print("recovered integer parameter",sorted(z.items()))

def n2(v):
    return dot(v,v)


def plane_identities(runs):
    rnd=Random(8881)
    parts=Counter()
    def centred():
        a,b=[rnd.randint(-8,8) for _ in range(2)]
        return a,b,-a-b
    def triple():
        return tuple(rnd.randint(-5,5) for _ in range(3))
    def d2(a,b):
        return a[0]*b[1]-a[1]*b[0]
    for _ in range(runs):
        X,Y=centred(),centred()
        U,V=centred(),centred()
        d=rnd.choice([-5,-2,-1,1,2,3])
        c=rnd.randint(-6,7)
        s0,l=rnd.randint(0,40),rnd.randint(-10,10)
        Q=F(n2(U)-n2(V),24*d)
        f=[]
        for t in range(10):
            s=s0+l*t+Q*t*t
            xx=plus(X,scale(t,U));yy=plus(Y,scale(t,V))
            A=prod((x+s)/3 for x in xx)
            B=prod((y+s-d)/3 for y in yy)
            assert 27*A==s**3-s*n2(xx)/2+prod(xx)
            assert 27*B==(s-d)**3-(s-d)*n2(yy)/2+prod(yy)
            f.append((A-B)**2-2*c*c*(A+B)+c**4)
        lead=sum((-1)**i*comb(8,i)*f[i] for i in range(9))/factorial(8)
        assert lead==d*d*Q**4/9
        assert not sum((-1)**i*comb(9,i)*f[i] for i in range(10))
        parts["leading term"]+=1
        parts["zero Q"]+=Q==0
        u=list(zip(U,centred()));v=list(zip(V,centred()))
        L=tuple(rnd.randint(-500,500) for _ in range(2))
        var=average([d2(plus(L,x),plus(L,y))**2 for x in u for y in v])
        assert var==average([d2(x,L)**2 for x in u])+average([d2(L,y)**2 for y in v])+average([d2(x,y)**2 for x in u for y in v])
        a,b=triple(),triple()
        A,B=prod(mul(a,a)),prod(mul(b,b))
        c=prod(a)-prod(b)
        assert (A-B)**2-2*c*c*(A+B)+c**4==0
        parts["squared differences"]+=1
    print("plane polynomials",sorted(parts.items()))


def exponents():
    # The continuous inequalities are in the proof. The grid includes endpoints.
    r,w,e,goal=F(9,20),F(57,100),F(1,40),F(7,8)
    size=(w-5*e)/8
    assert size==F(89,1600)
    assert e+2*r-size==F(1391,1600)<goal and e+r<goal
    H=1-r
    heavy=max(3+H*F(27,5),4+3*H,5+H)
    assert heavy==F(597,100) and heavy+2*r<6+goal==6+2*r-e
    cnt=0
    for g in range(26):
        for i in range(26-g):
            for j in range(26-g):
                gamma,bp,bq=map(lambda x:F(x,200),(g,i,j))
                good=max(bp,bq)+gamma<=e
                t=2*r+bp+bq+gamma-1
                assert r+3*max(0,t)<=(goal if good else 2*r)
                rho=r+max(0,w+r+bp-1 if good else t)
                assert rho<=F(1,2)+bp/2+bq
                if good:assert rho<=F(99,200)
                assert (rho+7-bp/2+14-bq+6)/4<=6+goal
                cnt+=1
    print("plane exponent checks",cnt,"area",size,"heavy",heavy)
    h=F(1,4)
    assert 3+6*h==4+2*h and (5+7-h)/2==6-F(1,8)
    cnt=0
    # Logarithms to base H, in twelfths, at the limiting n=H^4.
    for s,k,l in product(range(13),range(25),range(-12,25)):
        J=max(0,12-l,k-l)
        B=48+min(0,s-l)
        assert s+k<=B
        assert 3*s+2*k+min(0,max(l,s)-k)+min(0,s-l)+2*max(0,k-l)-2*J<=4*s+k<=72
        cnt+=1
    print("divisor exponent checks",cnt,"saving",h/2)


if __name__=="__main__":
    quick="--quick" in sys.argv
    exponents()
    verify_sums(2 if quick else 5)
    plane_identities(60 if quick else 900)
    genuine_shifts(8 if quick else 20,4 if quick else 6)
    print("PASS")
