"""Statistics for the original arithmetic series. Counts and inequalities are exact."""
from bounds import read,extract
from math import prod,comb,factorial
from fractions import Fraction as Q
from collections import Counter
from decimal import Decimal,localcontext
from pathlib import Path

def dec(y):
    with localcontext() as ctx:
        ctx.prec=40
        return str(Decimal(y.numerator)/Decimal(y.denominator))


def main():
    data=read()
    E={p:len(u|w) for p,(u,w) in data.items()}
    for X in (1000,2500,5000,6000,7000,8000,9000,10000):
        ps=[p for p in E if p<=X]
        e=[E[p] for p in ps]
        good=[p for p in ps if not E[p]]
        twins=[p for p in ps if p+2<=X and p+2 in data]
        both=[p for p in twins if not (E[p] or E[p+2])]
        total=[sum(comb(x,j) for x in e) for j in range(1,6)]
        print("X",X,"primes",len(ps),"good",len(good),"totals",*total,"twins",len(twins),"both",len(both))
    print("histogram",sorted(Counter(e).items()))
    print("good list",*good)
    print("good pair starts",*both)
    print("good fraction",Q(len(good),len(e)),dec(Q(len(good),len(e))))
    print("good twin fraction",Q(len(both),len(twins)),dec(Q(len(both),len(twins))))
    print("excluded 2 and 3. Both endpoints at most X.")
    for j,z in enumerate(total,1):
        y=Q(z,len(e))
        print("order",j,"exact",y,"decimal",dec(y),"target",Q(2**j,factorial(j)))
    t1,t2,t3,t4,t5=total
    A=-len(e)+t1-Q(3,4)*t2+Q(3,8)*t3
    B=-Q(5,4)*t2+Q(21,8)*t3-3*t4
    C=Q(25,4)*t2-Q(69,8)*t3+30*t5
    low=B*B/C-A
    high=Q(sum((x-2)**2*(x-5)**2 for x in e),100)
    print("bounds from aggregate moments alone",low,high)
    assert low<=len(good)<=high
    print("empty U",sum(not u for u,w in data.values()),"empty W",sum(not w for u,w in data.values()))
    print("simultaneous roots",[(p,j) for p,(u,w) in data.items() for j in sorted(u&w)])
    D=prod(Q(2+E[p],p) for p in data)
    W=prod(Q(2+len(w),p) for p,(u,w) in data.items())
    for label,x in (("CRT",D),("analytic",W)):
        k=len(str(x.denominator//x.numerator))-1
        assert 10**k*x<1 and 10**(k+1)*x>=1
        print(label,"upper density at most",dec(x),"strictly below 10^-"+str(k))
    G=prod(good)
    print("good product",G)
    print("good only exponent",(len(str(G))-1)//2)
    rows=[list(map(int,l.split())) for l in Path("digits.txt").read_text().splitlines()]
    exact,br=extract(data,rows)
    for p,q,x in br:
        print("necessary congruence if p does not divide m(m+1)",p,"m =",x,"mod",q)


if __name__=="__main__":
    main()
