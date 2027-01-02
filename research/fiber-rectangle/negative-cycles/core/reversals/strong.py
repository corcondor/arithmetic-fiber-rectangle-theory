"""Matchings and cumulants at arbitrary even row counts. Exact arithmetic.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from collections import defaultdict
from fractions import Fraction as Q
from math import comb, factorial as fac

def advance(old,h):
    # k = current number of telegraph factors, o = open pairs.
    # i = power of X in the homogeneous open-pair polynomial.
    tmp=defaultdict(Q)
    for (k,o,i),a in old.items():
        for l in (k+1,k-1):
            if l<0 or l>h:
                continue
            tmp[l,o+1,i+1]+=a*k
            tmp[l,o+1,i]+=a*k/2
            if o>i:
                tmp[l,o-1,i]+=a*k*(o-i)
    return tmp

def high(h):
    assert h>=2 and h%2==0
    # The first marked time creates one telegraph factor and one open pair.
    a={(1,1,1):Q(1),(1,1,0):Q(1,2)}
    for r in range(1,h):
        b=defaultdict(Q)
        for (k,o,i),v in a.items():
            if not k or max(k,o)>h-r:
                continue
            # Shift X -> X+tY and integrate against exp(-2(k+o)t).
            p=2*(k+o)
            w=v/p
            for j in range(i+1):
                b[k,o,i-j]+=w
                w=w*(i-j)/p
        a=advance(b,h-r-1)
    return a[0,0,0]*fac(h)

def signs(limit):
    # Absolute even sign cumulants, from the derivative of tan(z).
    vals=[0,1]
    for a in range(2,limit//2+1):
        vals.append(sum(comb(2*a-2,2*i-1)*vals[i]*vals[a-i] for i in range(1,a)))
    return vals

def main():
    H=20
    q=signs(H)
    print("h trace_multiplier/(two_cycles) strong_coefficient")
    for h in range(2,H+1,2):
        a=h//2
        b=Q(q[a],2**(a-1)*fac(a-1)**2)
        assert b>0 and (b==1 if a<=3 else b<last)
        last=b
        f=high(h)
        assert f>0
        if h==2: assert f==Q(3,8)
        if h==4: assert f==Q(63,64)==48*(Q(9,1024)+Q(25,4096)+Q(23,4096))
        print(h,b,f)
if __name__=="__main__":
    main()
