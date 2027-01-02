"""Exact depth-three coaction test. Arguments of Z are in decreasing order.
No symbolic libraries, no floating point, no PSLQ.
"""
from itertools import product
from math import comb, factorial
from functools import cache
from fractions import Fraction as F

@cache
def cut(word, orders):
    # Iterated Brown cuts. Only single-one cuts can survive all the way.
    if not orders: return int(not word)
    m=orders[0]
    aug='0'+word+'1'
    out=0
    for i in range(len(word)-m+1):
        block=word[i:i+m]
        if block.count('1')!=1: continue
        orient=int(aug[i+m+1])-int(aug[i])
        j=block.index('1')
        out+=orient*(-1)**j*comb(m-1,j)*cut(word[:i]+word[i+m:],orders[1:])
    return out

def deriv(indices,orders):
    word=''.join('1'+'0'*(i-1) for i in reversed(indices))
    return cut(word,orders)

def lie(indices,b=5):
    return (deriv(indices,(3,3,b))-2*deriv(indices,(3,b,3))+deriv(indices,(b,3,3)))

def mul(a,b):
    return tuple(sum(a[i]*b[j-i] for i in range(j+1)) for j in range(4))

def power(a,n):
    p=(1,0,0,0)
    for _ in range(n): p=mul(p,a)
    return p

def prefix(k,l):
    # alpha_l/z as a function of x=z/N, through x^3.
    y=l*(l-k)
    return (l,y,(2*l-k)*y,(2*l-k)**2*y+y*y)

def test(b):
    w=6+b
    p1,p2,p3=[prefix(4,j) for j in (1,2,3)]
    out=[0]*4
    for p in range(1,w-1):
        for q in range(1,w-p):
            r=w-p-q
            coeff=lie((p,q,r),b)
            # Right group minus left group at x, using 4-A_{4-i}(x)=A_i(-x).
            poly=mul(power(p3,p-1),mul(power(p2,q-1),power(p1,r-1)))
            for i in (1,3):out[i]-=2*coeff*poly[i]
    return out

if __name__=='__main__':
    assert deriv((5,3),(3,5))==0 and deriv((5,3),(5,3))==-5
    print('lie(5,3,3), lie(3,5,3), lie(3,3,5)',lie((5,3,3)),lie((3,5,3)),lie((3,3,5)))
    for b in (5,7,9,11,13):
        print('bracket',b,'weight',6+b,'lattice',test(b))

    assert test(5)==[0,0,0,41472]
    coeff=F(-3,2)*test(5)[3]
    ratio=coeff/lie((5,3,3))
    print("primitive functional on phi_7:",coeff)
    print("phi_7 vs Z(5,3,3):",ratio)
    print("relative contrast vs Z(5,3,3):",ratio*F(-28,factorial(6)))
    assert ratio==F(62208,5) and ratio*F(-28,factorial(6))==F(-12096,25)
