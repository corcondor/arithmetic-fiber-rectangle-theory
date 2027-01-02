"""Depth 3. Symbolic identity, recurrence and mod-41 classification."""
from math import comb
from fractions import Fraction as Q
from collections import Counter
import sympy as s
from check import recurrence

def expansion(d,e,X,Y,P,Q):
    T=e-d
    Z=T*(T+2)
    U=(e+d+2)*(e-2*d*P)+2*d*(d+1)*Q
    V=2*d*(T+2)*P+d*(T-4)-Z
    W=d*(d-2)*(Q-1)-4*d*T-Z
    return 4*(X*Y*U+X*V+Y*W+Z)

def sym_check():
    d,e,X,Y,P,Q=s.symbols('d e X Y P Q')
    g2=-2*d
    g3=4*d*((2*d+2)*X+d-2)
    def K(i,l,M,L):
        return 2*((d+2)*i*M-2*i*L+(e-d-2)*l*(M-L))
    F22=g2*X*P+K(1,1,X,1)
    F23=g3*Y*Q+K(1,2,Y,X)*g2+K(2,1,Y,1)*g2*X*P
    F33=F23+K(2,1,Y,1)*F22
    assert s.expand(F33-expansion(d,e,X,Y,P,Q))==0
    B=(2*d+2)*X+d-2
    left=s.expand(F33.subs(Y,1)+16*d*d*X*P-4*d*B*Q)
    assert P not in left.free_symbols and Q not in left.free_symbols
    assert s.degree(left,e)<=1
    print("Two-variable polynomial identity and affine remainder PASS")

def sign_check():
    count=0
    for d in range(2,55,2):
        for e in range(2,55,2):
            y=expansion(d,e,2**d,3**d,Q(2)**(e-d),Q(3)**(e-d))
            assert y==recurrence(d+1,e+1,3)[-1]
            assert y>0 if d!=e else y==0
            count+=1
    print("Exact specialization checks including diagonal:",count)

def classes():
    p=41
    assert pow(33,10,p)==40 and pow(33,4,p)==37
    out=Counter()
    for k in (8,16,24,32,40):
        row=Counter()
        for d in range(k,1641,40):
            X=pow(2,d,p)
            B=((2*d+2)*X+d-2)%p
            vals=[recurrence(d+1,2*n+1,3)[-1]%p for n in range(22)]
            R=[(x-2*y+z)%p for x,y,z in zip(vals,vals[1:],vals[2:])]
            assert R==[(-144*d*d*4**n+256*d*B*9**n)%p for n in range(20)]
            roots=[i for i,u in enumerate(R) if u==0]
            expected=20 if d%p==0 else int(pow(d*B,20,p)==1)
            assert len(roots)==expected
            if d==56: assert roots==[7]
            if d==8:
                assert all((v+8-8*n-4**n-7*9**n)%p==0 for n,v in enumerate(vals))
            row[len(roots)]+=1
        out.update(row)
        print("d mod 40, X mod 41, no root / one root / always zero:", k%40,X, row[0],row[1],row[20])
    assert out=={0:123,1:77,20:5}
    print("All 205 classes and 20 terminal shifts PASS")

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    sym_check()
    sign_check()
    classes()
