"""Exact orders in residue fields of the eight factors of the zeta numerator.

Use the Lucas certificates and polynomial operations in the companion paper.
No library for number fields or abelian varieties is required.
"""
from law import order
from powers import PERIOD
from regular import regular
from states import digits, mul, pgcd, Quotient, split, packed
from math import gcd
from collections import Counter

P = 41
F = [
    [25,1],
    [22,31,15,37,1],
    [15,6,23,38,1],
    [19,7,24,34,8,1],
    [17,30,35,35,25,40,1,2,4,19,1],
    [6,2,29,6,15,5,17,30,21,31,1],
    [30,3,2,5,7,13,5,31,29,8,0,40,19,1],
    [18,23,14,36,31,16,18,12,5,23,31,3,23,2,13,20,4,12,39,11,21,6,27,33,12,7,16,17,33,3,35,1],
]
# A root of the second factor in the residue field of the first.
ROOTS = {(1,2): [9,14,25,27], (4,5): [25,5,4,18,36,32,36,39,33,37]}


def phi(n):
    for q in split(n):
        n = n//q*(q-1)
    return n


def exponent(R,a,n):
    v = R.one
    while n:
        if n % 2:
            v = R.product(v,a)
        a = R.product(a,a)
        n //= 2
    return v


def evaluate(R,f,b):
    v = 0
    for c in reversed(f):
        a = R.product(v,b)
        v = a-a%P0+(a%P0+c)%P
    return v


P0 = 2**32


def ratio_orders(i,j,beta,orders):
    """Orders of alpha/beta^(p^r) for all relative positions."""
    K = Quotient(F[i],P)
    y = packed(beta)
    assert evaluate(K,F[j],y)==0
    k = len(F[j])-1
    v = []
    for r in range(k):
        # Both elements are killed by the known common period.
        z = K.product(K.x,exponent(K,y,orders[j]-1))
        a = PERIOD[P]//P
        assert exponent(K,z,a)==1
        for q in split(a):
            while a%q==0 and exponent(K,z,a//q)==1:
                a //= q
        v.append((a,phi(a)))
        y = exponent(K,y,P)
    print('cross',i,j,'(order,phi)',sorted(set(v)))
    if (i,j)==(1,2):
        counts = Counter(k for k,_ in v)
        # Four Frobenius translates for the first member, then reverse.
        assert counts[176610]==1 and phi(176610)==38976
        assert all(k!=176610 for k in (1682,70644,23548))
        print('ordered pairs of order 176610 among the quartics',2*4*counts[176610])
    return min(b for a,b in v)


def check():
    h = regular()
    product = [1]
    orders = []
    for i,f in enumerate(F):
        product = mul(product,f,P)
        d = len(f)-1
        K = Quotient(f,P)
        K.powers(P**d)
        assert K.power(P**d)==K.x
        for l in split(d):
            z = list(digits(K.power(P**(d//l)),d))
            z[1]=(z[1]-1)%P
            assert pgcd(f,z,P)==[1]
        a = order(f,PERIOD[P]//P)
        orders.append(a)
        t = [a//gcd(a,P**j-1) for j in range(1,d)]
        m = min((phi(x) for x in t),default=None)
        print('factor',i,'degree',d,'order',a,'min phi',m)
        if d>=5:
            assert m >= 2317120 > 2*3512*77
        if d==4:
            assert [(k,phi(k)) for k in t][1] == (1682,812)
            assert t[0]==t[2] and t[0] in (70644,23548) and phi(t[0])>=9744
    assert product == h
    assert ratio_orders(4,5,ROOTS[4,5],orders)>2*3512*77
    for i in (1,2):
        assert ratio_orders(i,0,[16],orders)>2*3512*8
    assert ratio_orders(1,2,ROOTS[1,2],orders)>=12992
    print('power collisions confined to the two quartic factors')
    assert 38976 > (2*3512//8)*8
    assert 9744 == 812*12 and 812==2*406
    print('multiplicity eight excluded, degree bound for multiplicity two or four',812)
    print('minimum dimension with repeated geometric factor',406)
    print('least absolute integer trace in the remaining linear class',16)
    assert 16**2>4*P
    cand=[(a,b) for a in range(-25,26) if (a-16)%41==0
          for b in range(-6*P,6*P+1,P)
          if 0<=a*a-4*(b-2*P) and b+2*P>=0 and
          (b+2*P)**2>=4*P*a*a]
    assert cand==[(16,123)]
    print('necessary trace and middle coefficient for a surface',cand)


if __name__=='__main__':
    check()
