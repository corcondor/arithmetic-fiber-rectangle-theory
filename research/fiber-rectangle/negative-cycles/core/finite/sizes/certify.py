"""Prove range safety and one-sided cumulative rounding bounds for large.cpp."""
from fractions import Fraction as Q
from math import factorial,prod
from pathlib import Path
from paths import fixed,law,mult
if not __debug__: raise RuntimeError("enable assertions")

def safety(h,n,sign):
    bins=law(h,n,sign)
    q=sorted(a for m,a in bins for _ in range(m))
    B=Q(1)
    partial=0
    for t in range(1,n):
        partial+=q[t-1]
        d=t*(n-t)
        assert -d<partial<=0
        B*=Q(d,d+partial)
    bound=(B.numerator+B.denominator-1)//B.denominator
    S=10**31
    assert S*bound*max(n,n*n//4)<2**128
    return bound,prod(m+1 for m,a in bins),S

pairs=[(4,9),(6,33),(8,129),(10,512),(10,513)]
def main():
    certificates={(h,n,s):safety(h,n,s) for h,n in pairs for s in [1,-1]}
    if not Path("large.txt").is_file():
        print("safety checks passed")
        return
    raw=[list(map(int,l.split())) for l in Path("large.txt").read_text().splitlines()]
    it=iter(raw)
    assert len(raw)==2*len(pairs)
    for h,n in pairs:
        out=[]
        states=0
        for s in [1,-1]:
            B,count,S=certificates[h,n,s]
            u,v,y,c,t=next(it)
            assert (u,v,y,c)==(h,n,s,count)
            lo,hi=Q(t,S),Q(t+B*n,S)
            out.append((lo,hi))
            states+=count
            assert 1<lo<hi<=B
            print("h N sign",h,n,s,"states",count,"B <=",B,"scaled enclosure",t,t+B*n)
        (l,u),(x,y)=out
        gap=l/y-1,u/x-1
        a=h//2
        diff=factorial(h-1)*factorial(a-1)*2**(h-1)
        r=[Q(2*n**h,diff)*d/(2+d) for d in gap]
        X=mult(r,Q((-1)**a*factorial(a-1),h)*prod(Q(n+2*i-h-1,n) for i in range(h+1)))
        assert min(mult(r,(-1)**a))>0
        print("total spins",h+n,"states",states,"delta cycles",diff,
              "percent",fixed(mult(gap,100),22),
              "R",fixed(r,6),"X",fixed(X,6) if n%2 else "NA")

if __name__=="__main__":main()

