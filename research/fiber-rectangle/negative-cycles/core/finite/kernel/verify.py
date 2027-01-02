"""Checks for the gap projection, dimension bounds and first variation."""
from fractions import Fraction as Q
import sympy as S
from classify import G,H,gaps,stats,laurent,direct
from slopes.check import companion_data, direct as triangular
from tower.check import phi

if not __debug__:
    raise RuntimeError("Enable assertions")


def count_test():
    def bound(w):
        return sum((w+1-2*j)**2//4 for j in range((w-1)//2+1))
    b=[1]
    for n in range(1,38):
        b.append(b[-1]+(b[-4] if n>=4 else 0))
    assert b[37]+1==82630 and bound(119)==73810
    u=S.Symbol('u')
    e=lambda k: k*(k+1)*(k+2)/3
    o=lambda k: (k+1)*(k+2)*(2*k+3)/6
    for j in range(1,102):
        assert bound(2*j)==int(e(S.Integer(j)))
        assert bound(2*j+1)==int(o(S.Integer(j)))
    for x in [9*e(u+59)-8*o(u+60),9*o(u+59)-8*e(u+61)]:
        assert all(c>0 for c in S.Poly(x,u).all_coeffs())
    for word in [3,5,(5,9),G(3),G(4),(0,(3,5),7),"E"]:
        w,m=stats(word)
        for i,bv,c in laurent(word):
            j=m-i-bv-c
            assert j>=0 and bv+2*c+2*j<=w-1
    print("m=39: independent 82630; ordinary evaluation kernel 82629; persistent kernel >=8820")


def gap_test():
    p,q=S.symbols("p q")
    D=p*q*(q*q-p*p)**3
    assert S.expand(gaps("E",(p-q,q,0,0))-D)==0
    assert S.cancel(gaps(G(2),(p-q,q))/D-(5*p*q-2*p*p-2*q*q)/(q*q-p*p)**2)==0
    assert S.expand(gaps(H(5),(p-q,q,0,0,0))-(p**4-q**4)*D)==0
    assert all(gaps("E",tuple(int(i==j) for i in range(4)))==0 for j in range(4))
    # Numeric evaluations of the full, unprojected polynomial at four signed points.
    for ns in [(0,),(1,),(2,),(0,0),(1,0),(0,1),(1,1),(0,0,0),(0,1,0)]:
        W=G(2)
        for i,n in enumerate(ns):
            if i: W=("E",W)
            for _ in range(n): W=(3,W)
        m=stats(W)[1]
        k=len(ns)+1
        p=tuple(range(2,k+2))
        def ratio(p):
            D=1
            for a,b in zip(p,p[1:]):
                D*=a*b*(b*b-a*a)**3
            xs=tuple(a-b for a,b in zip(p,p[1:]+(0,)))+(0,)*(m-k)
            return Q(gaps(W,xs),D)
        odd=sum(a*b*ratio((a*p[0],b*p[1])+p[2:]) for a in [-1,1] for b in [-1,1])/4
        val=Q(5*p[0]*p[1],(p[1]**2-p[0]**2)**2)
        for x,n in zip(p[1:],ns): val *= (x*x-p[0]**2)**n
        assert odd==val
    print("gap projection: symbolic seeds and 9 words OK")


def first_variation(m,j):
    # Direct leading symbol, with one separate dual variable for the variation.
    def seed(b,u):
        return {(i,r+b-1,mask):x*i**(b-1) for (i,r,mask),x in u.items()}
    def bracket(f,g):
        out={}
        for (i,r,a),x in f.items():
            for (l,s,b),y in g.items():
                if a&b: continue
                key=i+l,r+s,a|b
                out[key]=out.get(key,0)+x*y*(i*(s-2)-l*(r-2))
        return {k:v for k,v in out.items() if v}
    d=phi(G(m),{(1,-2,0):1,(j,-2,1):1},seed,bracket,bit=2)
    return d.get((m,2,0),0),d.get((m+j-1,2,1),0)


def jet_test():
    data=companion_data(28)
    assert data[6][1]%7==1
    L=triangular(28)
    for m in range(1,29):
        k,d=data[m]
        f=L[m]*2**(m-1)
        j=Q(-(m+5)*d-4*m*f,4*(m+4))
        assert j.denominator==1 and (f%7 or j%7)
        if m<=6:
            assert (f,j)==first_variation(m,5)
            assert first_variation(m,12)[1]%7==j%7
    assert direct(G(5))==35500032 and direct(H(5))==300561408
    assert direct("E")==-27520
    print("first variation: 28 companion checks, 12 direct dual-number checks OK")


if __name__=="__main__":
    count_test()
    gap_test()
    jet_test()
