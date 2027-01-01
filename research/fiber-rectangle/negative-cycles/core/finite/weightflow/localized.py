"""Weights at fixed depth. Exact sample checks for localized.md.
Python 3.10+. For large examples certify by products, without
constructing the full array. The theorem uses no sample calculations.
"""
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Enable assertions')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'rectangleperiods'))
from check import recurrence


def sign(x):
    return (x > 0) - (x < 0)


def expected(m,d,T):
    s = d+2
    if T < 0:
        return 1
    K = (T+s-1)//s
    if T >= m-1+K:
        return (-1)**(m-1)
    if T%s:
        return (-1)**(K-1)
    return None


def common(m,d,T):
    """Return r+1 numerators j^T G_j and one positive denominator."""
    s = d+2
    prods = [1]
    for i in range(1,m):
        prods.append(prods[-1]*(s*i-2))
    if T > 0:
        right = [1]*m
        for j in range(m-1,0,-1):
            right[j-1] = right[j]*(s*j+T-2)
        return [a*b*j**T for j,(a,b) in enumerate(zip(prods,right),1)],right[0]
    # All the denominators s*i occur exactly once, and j^(-T)
    # divides (m!)^(-T).
    f = factorial(m)
    g = [1]*m
    for j in range(m-1,0,-1):
        g[j-1] = g[j]*(s*j+T-2)
    return [a*b*(f//j)**(-T) for j,(a,b) in enumerate(zip(prods,g),1)],(
        s**(m-1)*factorial(m-1)*f**(-T))


def exact(m,d,T):
    s,r = d+2,m-1
    assert d >= 4 and d%2==T%2==0 and d+T>=2 and T and d<12*m and T<12*m
    b,B = [0,Q(1)],[0,Q(1)]
    for j in range(1,m):
        b.append(b[-1]*(1-Q(2,s*j)))
        B.append(B[-1]*(1+Q(max(0,T-2),s*j)))
    nums,den = common(m,d,T)
    P = Q(sum((-1)**i*comb(r,i)*a for i,a in enumerate(nums)),den)
    a = [0]+[(-1)**(j-1)*Q(j)**T*b[j]/B[j] for j in range(1,m+1)]
    for i in range(1,m):
        for j in range(m,i,-1):
            a[j] += a[j-1]*(1+Q(T-2,s*(j-1)))*B[j-1]/B[j]
    assert a[-1]==P
    g = [0,1]
    for M in range(2,m+1):
        g.append(sum(2*comb(M-2,i-1)*i**d*(2*(M-i)-s*i)*g[i]*g[M-i]
                     for i in range(1,M)))
    C = Q(abs(g[-1]),(2*s)**r*factorial(r)**(d+1))/b[m]
    assert Q(1,2)<=C<=2
    E = 0
    for M in range(1,m+1):
        v = Q(M**max(0,T),1)/B[M]
        err = Q(1,max(2,M-1)**d)
        gamma = Q(abs(g[M]),(2*s)**(M-1)*factorial(M-1)**(d+1))
        assert abs(gamma-C*b[M])<=2*m*m*err
        E += 8*m*m*2**M*comb(r,M-1)*err*v
    Z = recurrence(d+1,d+T+1,m)[-1]/((2*s)**r*factorial(r)*factorial(m)**d*B[-1])
    assert abs(Z-C*P)<=E
    if E<abs(C*P):
        assert sign(Z)==sign(P)==expected(m,d,T)
    return sign(P),sign(Z),E<abs(C*P)


def large(m,d,T):
    # For every M use m times that summand of (2), and C>=1/2.
    assert d>0 and d%2==T%2==0 and d+T>=2
    assert 4*m*m*(d+2)<=2**d and 6*m**3<=2**d and 8*sum(
        (Q(1,i) for i in range(1,m)),Q(0))<d+2
    a,b = common(m,d,T)
    p = sum((-1)**j*comb(m-1,j)*v for j,v in enumerate(a))
    assert sign(p)==expected(m,d,T)
    coeff = 16*m**3*b
    worst = None
    for j in range(1,m+1):
        # V_j <= j^max(T,0), drop B_j.
        x = coeff * 2**j * comb(m-1,j-1) * j**max(T,0)
        y = abs(p) * max(2,j-1)**d
        assert y>x
        worst = min(worst or (y//x,j),(y//x,j))
    print("m d T",m,d,T,"sign",sign(p),
          "ratio lower bound 2^%d at M=%d"%(worst[0].bit_length()-1,worst[1]))


if __name__=='__main__':
    count = certified = 0
    for m in (5,10,16,23,32,36):
        d = 2*m
        for T in (-d+2,-2,2,m-1-(m-1)%2,m+m%2,4*m):
            _,_,good = exact(m,d,T)
            count += 1
            certified += good
    print(count,"two-diagonal and full-recurrence checks,",certified,"separated by (2)")
    for m,d,T in ((10,6,8),(20,6,8),(24,6,16),(16,8,10),(28,8,10)):
        x,y,_ = exact(m,d,T)
        assert expected(m,d,T) is None
        print("Excluded multiple m d T",m,d,T,"P sign",x,"actual sign",y)
    for ix in ((512,288,-2),(512,288,-286),(512,288,2),(512,288,288),
               (512,288,292),(512,288,512),(512,288,514),(513,288,514),
               (1024,480,970),(1024,480,1024),(1024,480,1026)):
        large(*ix)
    print("PASS")
