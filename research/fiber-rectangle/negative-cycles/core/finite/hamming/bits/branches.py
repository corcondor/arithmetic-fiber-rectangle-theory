"""Finite certificates for the binary-prefix tree. Python 3.10 or later.

Requires laurent.py (the Laurent calculations accompanying the dual rows).
No enumeration to a growing depth is used.
"""
from functools import lru_cache
from laurent import expand

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

def val(x):
    assert x
    return (x & -x).bit_length() - 1

@lru_cache(None)
def residue(m, bits):
    return expand(bits, m)[0].get(0, 0)

def slope(m, bits):
    # F(x)=x^2 (x+1) R(x). Integral Taylor coefficients give
    # F'(m) = (F(m+2^bits)-F(m))/2^bits modulo 2^bits.
    step=1 << bits
    def F(x):
        return x*x*(x+1)*residue(x, 2*bits)
    delta=F(m+step)-F(m)
    assert delta%step==0
    return (1-delta//step)%step

def odd_bases():
    for m in range(1,64,2):
        assert slope(m,6)==(61 if m%4==1 else 13)
    # For r=5 and t=1, q>=6 reduces to m=-1 modulo 64.
    for q in (1,2,3,4,5,6):
        m=13*(1<<q)-1 if q<6 else -1
        u=13*m*m*(residue(m,8)//4)
        assert val(1-u)-1==(4 if q==2 else 2)
    print("Odd slopes mod 64 and initial states verified")

def descendants(k, state, g, L):
    # w holds L new bits of t, z holds L new bits of eta.
    count=[0,0]
    for w in range(0,1<<L,1 if state else 2):
        z=(g+k*w)%(1<<L)
        if ((w>>1)&~z)==0:
            count[z>>(L-1)]+=1
    return count

def odd_blocks():
    L=6
    minproductive=1<<L
    weights=[0,0]
    for k in (13,61):
        for g in range(1<<L):
            for state in (0,1):
                i,j=descendants(k,state,g,L)
                weights[state]=max(weights[state],2*i+3*j)
                if state:
                    minproductive=min(minproductive,j)
    assert (minproductive,*weights)==(5,33,51)
    print(f"L={L}, min productive children {minproductive}, max weights {weights}")

def even_bases():
    # m=R0 + 2^(2b+3)t, v(R0)=b, chosen initial t0 enforces
    # eta(t0) even regardless of whether that extra condition is needed.
    for b in (1,2):
        D=2*b+3
        t0=b-1
        lengths=[]
        exponents=[]
        for R0 in range(1<<b,1<<D,2<<b):
            m=R0+(t0<<D)
            R=residue(m,12)
            assert R%32==20
            u=((m>>b)**2)*(m+1)*(R//4)
            h=t0-(u+1)//2
            n0=1+val(h)
            assert 2<=n0<=8
            e=val(slope(m,10)-1) if b==1 else b+3
            assert e>=2 and D+n0>=e+1
            lengths.append(n0)
            exponents.append(e)
        if b==1:
            assert lengths==[4,2,6,2,4,2,7,2]
            assert exponents==[6,5,9,5,6,5,7,5]
        print(f"b={b}, n0={lengths}, e={exponents}")

if __name__=='__main__':
    odd_bases()
    odd_blocks()
    even_bases()
