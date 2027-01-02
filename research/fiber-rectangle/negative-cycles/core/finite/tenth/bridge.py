"""Exact polynomial checks for bridge.md. Python 3.10+, standard library."""
from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'fourth'))
from intervals import lie

def phi(v):
    if len(v)==2:
        return (v[1]-v[0])**4
    return sum(((x-v[i-1])**2-(x-v[(i+1)%len(v)])**2)*phi(v[:i]+v[i+1:])
               for i,x in enumerate(v))

def grid(a,c):
    return (0,a,1+a,1+a+c)

def jpair(v):
    a,b=v[1]-v[0],v[2]-v[1]
    return 256*(a*a+a*b+b*b)**3,(a*b*(a+b))**2

def jet(f,deg,order):
    """Coefficients modulo t**(order+1) by Newton forward differences."""
    vals=[f(i) for i in range(deg+1)]
    out=[Q(0)]*(order+1)
    base=[Q(1)]+[Q(0)]*order
    for i in range(deg+1):
        out=[y+vals[0]*x for x,y in zip(base,out)]
        base=[((base[j-1] if j else 0)-i*x)/(i+1) for j,x in enumerate(base)]
        vals=[y-x for x,y in zip(vals,vals[1:])]
    return out

def jets(f,deg,order):
    b=jet(lambda t:phi(f(t)),8*deg,order)
    n,d=(jet(lambda t:jpair(f(t))[i],6*deg,order) for i in range(2))
    val=[]
    for k in range(order+1):
        val.append((n[k]-sum(d[k-i]*val[i] for i in range(k)))/d[0])
    return b,val

def local():
    # The second jets have total degree <=2 in alpha, beta.
    for A in range(-3,4):
        for B in range(-4,5):
            def f(t):
                return tuple(i+A*t*i*i+B*t*t*i**3 for i in range(4))
            b,j=jets(f,2,2)
            assert b==[0,0,576*(A*A+B)]
            assert j==[1728,0,5184*A*A]
            assert b[2]-j[2]/3==-576*(2*A*A-B)
    print('63 inverse-chart checks (polynomial degree at most two)')
    def actual(t):
        def at(i):
            c=[i]
            for n in range(1,4):
                c.append(sum(c[k]*c[n-1-k] for k in range(n))-4*c[-1])
            return sum(x*t**k for k,x in enumerate(c))
        return tuple(at(i) for i in range(4))
    b,j=jets(actual,3,3)
    assert b==[0,0,1728,-20736] and j==[1728,0,5184,-41472]
    assert tuple(b[2:])==list(lie(3))[-1][1:]
    print('actual F3 through cubic order',*b)
    print('actual j012 through cubic order',*j)
    print('F3 minus (j-j0)/3 at cubic order',b[3]-j[3]/3)
    for a in range(-5,6):
        def centered(t):
            return grid(1+a*t*t-t,1+a*t*t+t)
        assert jets(centered,2,2)[0]==[0,0,192*a+144]
    print('11 centered deletion jets')
    for s in (1,2,3,4):
        for q in (-3,0,4,7):
            # A common affine term changes the ambient scale, not the coefficient.
            def v(t):
                return tuple(q+(1+q*t)*(i+s*i*i*t+2*s*s*i**3*t*t) for i in range(4))
            b,j=jets(v,3,2)
            assert b[2]==j[2]/3==s*s*j[0]
    print('16 affine gauge and speed checks')

def H(s):
    return -4*s**5-10*s**4+12*s**3+46*s**2+32*s+5

def N(s):
    return Q(16*s*(s+1)**2*(2*s+1)**2*H(s),(s+2)**3)

def finite():
    # At 13 values of s, verify the even polynomial after reduction d^2=w.
    # Multiplying by (s+2)^4 gives degree <=12 in s.
    for s in range(1,14):
        w=Q(s*(s*s-1),s+2)
        def g(d):
            return phi(grid(s-d,s+d))
        coeff=jet(g,8,8)
        assert not any(coeff[1::2])
        actual=sum(c*w**i for i,c in enumerate(coeff[::2]))
        assert actual==N(s)*Q(s-1,(s+1)*(2*s+1))
        ac=Q(s*(2*s+1),s+2)
        prod=(4*ac+4*s+1)*(ac+4*s+4)/ac
        ratio=Q(s*s*(s+1)**2*(2*s+1)**3*H(s),4*(s+2)**2*(6*s*s+13*s+8)*(12*s*s+13*s+2))
        assert 64*prod*ratio==N(s)
    print('finite-grid identity: 13 points, cleared degree <=12')
    L=[55665,517506,1038365,1048128,641280,249792,60800,8448,512]
    assert all(c>0 for c in L)
    for w in range(11): # degree <=10 after clearing denominators
        s=w+1
        m=(s+1)*(2*s+1)
        assert s*(s+2)*(m-3)**2-(s*s-1)*(m+3)**2==(2*s+1)*(4*s**4-11*s**2+16)
        assert 2*(s+2)**3*(N(s)-1728-Q(10269,2)*w)==w*(1-w)*sum(c*w**i for i,c in enumerate(L))
    print('two polynomial certificates for the lower bound')
    for s in map(Q,(1,Q(5,4),Q(3,2),Q(7,4),2)):
        print('s',s,'N',N(s))
    assert N(3)<0

if __name__=='__main__':
    if not __debug__: raise RuntimeError('assertions required')
    local()
    finite()
