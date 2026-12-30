"""Variable polynomial minorant for the actual prime data. All quantities exact."""
from fractions import Fraction as Q
from math import comb
from moments import newton, read, lower


def u(x):
    return 1-Q(x,4)


def v(x):
    return Q(x*(2*x-9),4)


def main():
    e = [len(a|b) for a,b in read().values()]
    fs = [lambda x:(x-1)*u(x)**2, lambda x:(x-1)*u(x)*v(x),
          lambda x:(x-1)*v(x)**2]
    coeffs = [newton(f) for f in fs]
    for name,row in zip("ABC",coeffs):
        print(name,*row)
    assert coeffs == [[-1,1,Q(-3,4),Q(3,8),0,0],
                      [0,0,Q(-5,4),Q(21,8),-3,0],
                      [0,0,Q(25,4),Q(-69,8),0,30]]
    assert [sum(c*t for c,t in zip(row,[1,2,2,Q(4,3),Q(2,3),0])) for row in coeffs]==[0,-1,1]
    assert all(lower(x)==(1-x)*(u(x)+v(x)/9)**2 for x in range(6))
    totals = [0]*6
    A = B = C = Q(0)
    zeros = 0
    for n,x in enumerate(e,1):
        zeros += x==0
        totals = [t+comb(x,j) for j,t in enumerate(totals)]
        A,B,C = [t+f(x) for f,t in zip(fs,[A,B,C])]
        assert [A,B,C] == [sum(c*t for c,t in zip(row,totals)) for row in coeffs]
        assert C>=0 and zeros+A>=0 and (zeros+A)*C >= B*B
        count = B*B/C-A if C else -A
        assert -A-2*B/9-C/81 <= count <= zeros
        if n in (1,93,166,365,548,len(e)):
            print("primes",n,"sum A B C",A,B,C,"count bound",count,"actual",zeros)
    assert count==Q(467292,6815) and zeros==82
    print("checked every cutoff",len(e))


if __name__=="__main__":
    main()
