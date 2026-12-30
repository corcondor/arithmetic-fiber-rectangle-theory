"""Exact tests for marks.md, no external dependencies."""
from fractions import Fraction as F
from itertools import permutations


def phi(v):
    return sum(((v[i-1]-v[i])**2-(v[i]-v[(i+1)%3])**2)
               *(v[i-1]-v[(i+1)%3])**4 for i in range(3))


def test(v):
    x,y,z=(t-F(sum(v),3) for t in v)
    p,q=x*y+y*z+x*z,-x*y*z
    V=(y-x)*(z-y)*(z-x)
    c4,c6=-48*p,-864*q
    delta=-16*(4*p**3+27*q**2)
    j=c4**3/delta
    assert delta==16*V**2
    assert c6*V==-32*phi(v)
    assert j-1728==(8*phi(v)/V**2)**2
    return j


def check_mark(d):
    B=(1+d*d)/(1-d*d)
    tau=d*(1-d*d)/(1+d*d)**2
    a,b=B*(1-d), B*(1+d)
    v=(-a,F(0),b)
    assert [t-tau*t*t for t in v]==[-1,0,1]
    j=test(v)
    D=a*a+a*b+b*b
    V=a*b*(a+b)
    assert D==B**2*(3+d*d)
    assert -phi(v)/(2*V*B**3)==d*(9-d*d)
    # Z times sqrt(3+d^2) avoids numerical square roots.
    for t in v:
        W=3*t/B-2*d
        assert W**3-3*(3+d*d)*W-2*d*(9-d*d)==0
    A2=d*d*(9-d*d)**2/(3+d*d)**3
    assert j==1728/(1-A2)==64*(3+d*d)**3/(1-d*d)**2


def check_grid(k):
    # Recover jets by Newton interpolation for polynomials of degree <=12.
    def jet(P):
        a=[P(i) for i in range(13)]
        # Incremental expansion of the Newton basis binom(x,r) modulo x^3.
        b=[F(1),F(0),F(0)]
        t=[0,0,0]
        for r in range(13):
            t=[x+a[0]*y for x,y in zip(t,b)]
            b=[((b[i-1] if i else 0)-r*b[i])/(r+1) for i in range(3)]
            a=[y-x for x,y in zip(a,a[1:])]
        return tuple(t)
    def root(i):
        y1=i*(i-k)
        y2=(2*i-k)*y1
        def y(x):
            return i+x*y1+x*x*y2
        assert jet(lambda x: y(x)+x*y(x)*(k-y(x)))==(i,0,0)
        return y
    Y=[root(i) for i in range(3)]
    def v(x):
        return tuple(y(x) for y in Y)
    assert jet(lambda x:phi(v(x)))[:2]==(0,-36)
    def P(x):
        r,s,t=v(x)
        a,b=s-r,t-s
        return 256*(a*a+a*b+b*b)**3, (a*b*(a+b))**2
    N=jet(lambda x:P(x)[0])
    D=jet(lambda x:P(x)[1])
    assert D[0]!=0
    assert N==(1728*D[0],1728*D[1],1728*D[2]+5184*D[0])
    print('k',k,'[x]Phi2 = -36, j = 1728 + 5184 x^2 mod x^3')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    cells=list(permutations(range(-4,5),3))
    for v in cells:
        test(v)
    print('labelled triples',len(cells))
    for i in range(-99,100):
        check_mark(F(i,100))
    print('centered triples',199)
    for k in (3,4):
        check_grid(k)
