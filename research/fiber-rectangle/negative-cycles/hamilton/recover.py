"""Decode a long derivative, or a Taylor coefficient for rings of length >=3.
All computations use enclosing integer intervals, with a common binary scale.
Python 3.10+, standard library. Run without arguments to reproduce recover.txt.
"""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")


def atan_inv(a,B):
    # Integer enclosures in units 2**(-B).
    D = 1<<B
    lo = hi = j = 0
    q = a
    while True:
        r = D//((2*j+1)*q)
        if r==0:
            return lo-1,hi+1
        if j%2:
            lo -= r+1
            hi -= r
        else:
            lo += r
            hi += r+1
        q *= a*a
        j += 1


@lru_cache(None)
def pi_bounds(B):
    a,b = atan_inv(5,B)
    c,d = atan_inv(239,B)
    return 16*a-4*d,16*b-4*c


def sine(j,L,B):
    assert 1 <= j <= L
    D = 1<<B
    if j==L:
        return D,D
    a,b = pi_bounds(B)
    u,v = a*j//(2*L),-((-b*j)//(2*L))
    lo,hi = u,v
    x,y = u*u>>B,-((-v*v)>>B)
    k = 0
    while True:
        k += 1
        m = 2*k*(2*k+1)
        u,v = (u*x>>B)//m,-(((-v*y)>>B)//m)
        if v<=1:
            assert 0<lo-1<=hi+1
            return lo-1,hi+1
        if k%2:
            lo,hi = lo-v,hi-u
        else:
            lo,hi = lo+u,hi+v


def times_positive(iv,pos,B):
    u,v = iv
    a,b = pos
    assert a>0
    return (u*(a if u>=0 else b))>>B, -((-v*(b if v>=0 else a))>>B)


def mode(n,j,L,B):
    # Contribution -2 sin(theta) [w^n] sqrt(1+w+w^2/(4 sin(theta)^2)).
    D = 1<<B
    a,b = sine(j,L,B)
    d = (D**3//(4*b*b),-((-D**3)//(4*a*a)))
    u = D,D
    v = D//2,D//2
    for k in range(2,n+1):
        x,y = times_positive(u,d,B)
        t = 2*(3-k)
        lo = (3-2*k)*v[1]+min(t*x,t*y)
        hi = (3-2*k)*v[0]+max(t*x,t*y)
        u,v = v,(lo//(2*k), -((-hi)//(2*k)))
    x,y = times_positive(v,(a,b),B)
    return -2*y,-2*x


def response(n,L,B,taylor=False):
    assert n>=2
    if L==1:
        return 0,0
    lo = hi = 0
    for j in range(1,L,2):
        a,b = mode(n,j,L,B)
        lo += 2*a
        hi += 2*b
    # The central mode, when present, has an affine positive square root.
    c = 1 if taylor else factorial(n)
    return F(lo*c,1<<B),F(hi*c,1<<B)


@lru_cache(maxsize=20)
def table(T,n,taylor):
    if T < 1 or n<16*T:
        raise ValueError("Use a positive total and order >= 16 times the total")
    B = 64+n*(T.bit_length()+3)+(0 if taylor else factorial(n).bit_length())
    while True:
        vals = [F(0)]*(T+1)
        for L in range(2,T+1):
            if taylor and L<3:
                continue
            a,b = response(n,L,B,taylor)
            if (b-a)*16*T>1:
                break
            vals[L] = (a+b)/2
        else:
            return tuple(vals)
        B *= 2


def encode(parts,n,taylor):
    if not parts or min(parts)<(3 if taylor else 1):
        raise ValueError("The Taylor mode requires lengths >=3, otherwise lengths >=1")
    vals = table(sum(parts),n,taylor)
    return round(sum(vals[j] for j in parts))


def decode(value,T,n,taylor):
    # The real observation must be within one of the given integer.
    vals = table(T,n,taylor)
    floor = 3 if taylor else 1
    extra = T
    residual = F(value)
    parts = []
    for j in range(T,floor,-1):
        assert abs(vals[j])>7
        count = round(residual/vals[j])
        if not 0<=j*count<=extra:
            raise ValueError("No compatible list")
        parts.extend([j]*count)
        extra -= count*j
        residual -= count*vals[j]
    q,r = divmod(extra,floor)
    if r or abs(residual-q*vals[floor])>F(17,16):
        raise ValueError("No compatible list")
    parts.extend([floor]*q)
    # An input outside the promised tolerance is not certified by this test.
    return tuple(reversed(parts))


def samples():
    from chain import partitions
    from response import deriv,S
    count = 0
    for order in range(2,18):
        for L in range(1,22):
            a,b = response(order,L,320)
            c,d = deriv(order,L)
            assert max(a,F(c,S))<=min(b,F(d,S))
            count += 1
    print("independent interval recurrence against finite sums",count)
    for taylor in (False,True):
        count = digits = 0
        floor = 3 if taylor else 1
        for T in (4,8,12,16):
            for n in (16*T,16*T+1):
                vals = table(T,n,taylor)
                for j in range(floor+1,T+1):
                    assert abs(vals[j])>8
                    assert all((abs(vals[k])+F(1,16*T))*32*T <
                               (abs(vals[j])-F(1,16*T))*k for k in range(floor,j))
                for parts in partitions(T,floor):
                    value = encode(parts,n,taylor)
                    assert decode(value,T,n,taylor)==parts
                    digits = max(digits,len(str(abs(value))))
                    # Exercise both ends of the tolerance interval.
                    exact_mid = sum(vals[j] for j in parts)
                    for offset in (F(-15,16),F(15,16)):
                        assert decode(exact_mid+offset,T,n,taylor)==parts
                    count += 1
        print("Taylor" if taylor else "derivative",
              "round trips with two extra offsets",count,"max digits",digits)
    v = encode((3,5),128,True)
    print("Taylor order 128 total 8 sample",v,"gives",decode(v,8,128,True))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--encode",type=int,nargs="+",metavar="L")
    g.add_argument("--value",help="integer within one of the exact response")
    ap.add_argument("--total",type=int,help="total length to decode")
    ap.add_argument("--order",type=int,help="default 16 times the total")
    ap.add_argument("--taylor",action="store_true",
                    help="Taylor coefficient instead of derivative, all lengths >=3")
    args = ap.parse_args()
    if args.encode is None and args.value is None:
        if args.total is not None or args.order is not None or args.taylor:
            ap.error("Specify --value or --encode")
        samples()
        return
    if args.encode:
        T = sum(args.encode)
        if args.total not in (None,T):
            ap.error("Incorrect total")
    else:
        T = args.total
        if not T or T<1 or not args.value.removeprefix("-").isdigit():
            ap.error("Provide --total and a signed integer for --value")
    n = 16*T if args.order is None else args.order
    try:
        if args.encode:
            print(Decimal(encode(tuple(args.encode),n,args.taylor)))
        else:
            print(*decode(int(Decimal(args.value)),T,n,args.taylor))
    except ValueError as e:
        ap.error(str(e))


if __name__=="__main__":
    main()
