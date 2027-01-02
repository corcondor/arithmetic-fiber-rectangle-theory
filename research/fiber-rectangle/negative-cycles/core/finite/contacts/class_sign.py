"""Sign of the local discriminant versus imaginary quadratic class numbers.

One side uses the leading coefficient of the Hasse polynomial. The other
enumerates reduced forms. The small character sum is a third check.
Standard library only.
"""
from collections import Counter
from math import isqrt


def reduced(p):
    # Fundamental discriminant -p. A reduced [a,b,c] satisfies
    # |b| <= a <= c and b>=0 if either inequality is an equality.
    assert p%4==3
    h=0
    for a in range(1,isqrt(p//3)+1):
        for b in range(1,a+1,2):
            c,r=divmod(p+b*b,4*a)
            if r or c<a:
                continue
            h+=1 if a==c or b==a else 2
    return h


def coeff(p):
    d=(p-1)//2
    q=(p-1)//6
    # Leading term of H comes from i cubics, j linear terms and q constants.
    i=(q+d)//2
    j=p-1-3*i
    assert j in (0,1) and i+j+q==d
    x=y=1
    for t in range(q):
        x=x*(d-t)%p
        y=y*(t+1)%p
    return x*pow(y,-1,p)*pow(4,i,p)*pow(-pow(3,-1,p)*(d-q),j,p)%p


def sign(a,p):
    v=pow(a,(p-1)//2,p)
    assert v in (1,p-1)
    return 1 if v==1 else -1


def signs(p):
    q=(p-1)//6
    d=1+p*q
    # Resultant unit, then discriminant unit (remove sign and mark).
    x=sign(-3*coeff(p),p)**q
    y=x*sign(3,p)**q*sign(-1,p)**(d*(d-1)//2)
    return x,y


def test(limit=20000):
    tally=Counter()
    print('p  h(-p)   third-sum  resultant-unit  discriminant-unit')
    for p in range(13,limit+1,2):
        if any(p%i==0 for i in range(3,isqrt(p)+1,2)):
            continue
        x,y=signs(p)
        if p%4==1:
            assert (x,y)==(1,1)
        else:
            h=reduced(p)
            assert h%2
            squares={j*j%p for j in range(1,(p+1)//2)}
            s=sum(1 if i in squares else -1 for i in range(1,p//3+1))
            assert 2*s==(3-sign(3,p))*h
            if p%12==7:
                assert x==-1 and y==sign(2,p)
            else:
                assert y==(-1)**((h-1)//2)
                assert x==-sign(2,p)*y
            if p<110 or p in [131,167,limit]:
                print(p,h,s,x,y)
        tally[p%12,y]+=1
    print('limit',limit,'prime count',sum(tally.values()))
    for (r,j),n in sorted(tally.items()):
        print('p mod 12',r,'sign',j,'count',n)


if __name__=='__main__':
    test()
