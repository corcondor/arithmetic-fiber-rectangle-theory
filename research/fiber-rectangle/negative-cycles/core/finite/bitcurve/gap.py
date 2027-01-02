"""Separation of critical scales by a derivative of the dyadic residue."""
from jets import parameters

if not __debug__:
    raise SystemExit('Enable assertions')


def slope(r,e,bits):
    assert r%32==20 and e%128==64
    p=r//4
    a=(r+e)//4
    return (-5*a*pow(p*p,-1,1<<bits))%(1<<bits)


def first(U,N):
    M=1<<N
    for t in range(1,N+5):
        for sign in (1,-1):
            Q=sign<<t
            lo=min(40*Q,48*Q)-48
            hi=max(40*Q,48*Q)-40
            a = lo+1+((Q-1)*U-lo-1)%M
            assert lo<a<=lo+M
            if a<hi:
                return t,sign
    raise AssertionError


def bounds(r,e,end):
    U=slope(r,e,end)
    for N in [7,9,12,16,17,18,24,32,40,48,64,80,96,128,256,512,1024,2048,4096,8191]:
        if N>end: continue
        t,sign=first(U,N)
        print("precision",N,"guaranteed gap",t,"first allowed sign",sign)


if __name__=='__main__':
    r,e,_=parameters()
    bounds(r,e,8191)
