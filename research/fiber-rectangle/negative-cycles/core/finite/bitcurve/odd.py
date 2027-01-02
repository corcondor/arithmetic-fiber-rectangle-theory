"""Odd members m+1=J*2**b. Certify a full range of multipliers."""
from math import isqrt, comb
from jets import jets, val, parameters

if not __debug__:
    raise SystemExit('Assertions are required')


def norm(p):
    return p[0]**2+p[1]**2


def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]


def add(p,q,k):
    return p[0]+k*q[0], p[1]+k*q[1]


def gauss(p,q):
    while True:
        if norm(q)<norm(p):
            p,q=q,p
        s=norm(p)
        t=(dot(p,q)+s//2)//s
        if not t:
            return p,q
        q=add(q,p,-t)


def known(R,i,x):
    return sum(r*((-1)**(j-i))*comb(j,i)
               for j,r in enumerate(R) if j>=i)%(1<<x)


def candidates(p,q,H2):
    # Ball of squared radius 2*H2 in coordinates (J,16*l-3*J).
    a=norm(p)
    b=dot(p,q)
    d=abs(p[0]*q[1]-p[1]*q[0])
    r=2*H2*a
    K=isqrt(r)//d
    for k in range(-K,K+1):
        s=isqrt(r-(d*k)**2)
        for j in range(-((s+k*b)//a), (s-k*b)//a+1):
            J=p[0]*j+q[0]*k
            if J<=0 or J%2==0 or J*J>=H2:
                continue
            V=p[1]*j+q[1]*k
            if -J<=V<J:
                assert (V+3*J)%16==0
                yield J,(V+3*J)//16


def sweep(A,limit,shift):
    R=jets(105,95)
    a=known(R,0,95)
    assert a%65536==36468 and (A-a//4)%(1<<93)==0
    r1=known(R,1,95)
    B=(r1-2*a)//4 % (1<<93)
    assert val(B)==1
    # At exponent b the linear filter on l is l=A*J mod 2**(b+1).
    p,q=(1,-3),(0,16)
    n=tail=0
    worst=-1
    for b in range(-1,limit):
        D=1<<(b+1)
        # p,q span l=A*J mod 2**(b+1). Extend by one bit.
        f=(3-16*A)%(32*D)
        def ok(t):
            return ((t[1]+f*t[0])%(32*D))==0
        if ok(p):
            p,q=q,p
        assert not ok(p)
        if not ok(q):
            q=add(q,p,1)
        p,q=gauss(add(p,p,1),q)
        assert ok(p) and ok(q)
        assert abs(p[0]*q[1]-p[1]*q[0])==32*D
        if b+1<10:
            continue
        e=b+1
        H2=D<<(2*shift)
        # Exact first-order matching would further require v(l-J*A)==e+1.
        for J,l in candidates(p,q,H2):
            n+=1
            h=min(2*e,e+23)
            z=(l-J*((A % (1<<h))+((B*J)%(1<<(h-e)))*D))%(1<<h)
            if not z:
                assert e<=40
                m=D*J-1
                t=0
                for i in reversed(R):
                    t=(t*m+i)%(1<<95)
                z=(l-J*m*m*(t//4))%(1<<93)
                tail+=1
            v=val(z)
            if v-e>worst:
                worst=v-e
                record=e,J,l
            assert 20*(v+5)<D, (v,e,J,l)
    print("last scale",limit,"multiplier shift",shift)
    print("tested",n,"higher Taylor",tail)
    print("max v(l-JP)-b",worst,"at b,J,l",record)


if __name__=='__main__':
    _,_,m=parameters()
    sweep(m//4,4096,6)
