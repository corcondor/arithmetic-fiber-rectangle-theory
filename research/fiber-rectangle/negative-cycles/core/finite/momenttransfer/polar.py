"""Independent endpoint-grid and Poisson-symbol checks. Python 3.10+."""
from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import factorial as fac, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def grids(cs):
    """Evaluate both pivots before summing over labelled orders.
    Direct cyclic deletion on every ordered interval, no symbol recursion.
    Return the full series up to the selected order after removing z^w.
    """
    m=len(cs)-1
    C=sum(cs)
    assert C
    def mul(a,b):
        return tuple(sum(a[i]*b[l-i] for i in range(l+1)) for l in range(m+1))
    def sub(a,b):
        return tuple(x-y for x,y in zip(a,b))
    @cache
    def pos(j):
        a=[j]
        for n in range(m):
            a.append(sum(a[i]*a[n-i] for i in range(n+1))-C*a[n])
        return tuple(a)
    @cache
    def sq(a,b):
        g=sub(pos(a),pos(b))
        return mul(g,g)
    @cache
    def cyclic(I):
        if len(I)==2:
            return mul(sq(*I),sq(*I))
        terms=[]
        for i,b in enumerate(I):
            a,c=I[i-1],I[(i+1)%len(I)]
            terms.append(mul(sub(sq(a,b),sq(b,c)),cyclic(I[:i]+I[i+1:])))
        return tuple(map(sum,zip(*terms)))
    total=[0]*(m+1)
    for order in permutations(cs):
        I=[0]
        for a in order:
            I.append(I[-1]+a)
        first=cyclic(tuple(I[:-1]))
        reverse=cyclic(tuple(I[:0:-1]))
        total=[t+(-1)**m*x+y for t,x,y in zip(total,first,reverse)]
    return tuple(Q(t*prod(cs),C) for t in total)

@cache
def symbol(inp):
    """Polarized leading symbol for labelled pairs (frequency, v exponent)."""
    m=len(inp)-1
    if m==0:
        return inp[0][0]**4
    C=sum(x for x,s in inp)
    S=sum(s for x,s in inp)
    val=0
    for i,(x,s) in enumerate(inp):
        rest=inp[:i]+inp[i+1:]
        # -D_F(A) plus [F,A]. Bare U or A has frequency x.
        y=C-x
        b=4*m+S-s
        val+=(x*x*(y*(s+2)-x*b)-C*C*(y*s-x*b))*symbol(rest)
        for j,(z,r) in enumerate(rest):
            # D_A(F), internal [A,U] with A at x and U at z.
            merged=rest[:j]+rest[j+1:]+((x+z,s+r+4),)
            val+=x*x*(x*r-z*(s+2))*symbol(tuple(sorted(merged)))
    return val

def polar(cs):
    m=len(cs)-1
    assert sum(cs)
    f=sum(x*symbol(tuple(sorted((c,0) for c in cs[:i]+cs[i+1:])))
          for i,x in enumerate(cs))
    return Q((-2)**m*prod(cs)*(-4*m)*f,sum(cs))

def interpolate(vals):
    # Newton forward differences on 1,...,len(vals).
    coeff=[0]*len(vals)
    base=[1]
    while vals:
        for i,b in enumerate(base):
            coeff[i]+=Q(vals[0]*b,fac(len(base)-1))
        vals=[y-x for x,y in zip(vals,vals[1:])]
        base=[x-len(base)*y for x,y in zip([0]+base,base+[0])]
    assert all(c.denominator==1 for c in coeff)
    return list(map(int,coeff))

def main():
    for m,L in enumerate((0,1,-36,1728,144000)):
        if m<2:
            continue
        for cs in [tuple(range(1,m+2)),tuple((-1)**i*(i+1) for i in range(m+1))]:
            a=grids(cs)
            assert not any(a[:-1]) and a[-1]==polar(cs)
            print("marks",cs,"Q",a[-1])
        r=[]
        for j in range(1,2*m+3):
            cs=(j,)+(1,)*m
            a=grids(cs)
            assert not any(a[:-1]) and a[-1]==polar(cs)
            r.append(a[-1]/(j*j))
        p=interpolate(r[:2*m+1])
        assert sum(x*(2*m+2)**i for i,x in enumerate(p))==r[-1]
        assert sum(p)==(-1)**(m+1)*8*m*fac(m)*L
        assert sum(i*x for i,x in enumerate(p))*(m+1)==2*m*sum(p)
        assert p[-1]==(-1)**(m+1)*2**(m+2)*m*m*fac(2*m-2)
        D=2**(2*m+1)*m*m*fac(m-1)
        assert all(x%D==0 for x in p) and (p[-1]//D)%2==1
        V=[x//D for x in p]
        print("V ascending",V)
        for a,b in ((1,2),(3,2),(5,8),(1025,1024),(-1,2)):
            num=sum(x*a**i*b**(2*m-i) for i,x in enumerate(V))
            assert num%2==1
            assert polar((Q(a,b),)+(1,)*m)==Q(D*a*a*num,b**(2*m+2))
        print("m",m,"R ascending",p,"Q(1)",sum(p),"mixed",p[-1]*fac(2*m+2)*2**m)
    print("PASS")

if __name__=="__main__":
    main()
