"""The quadratic resolvent over the reals. Same integer balls, lower precision."""
import hilbert41 as h
from fields41 import powers
from math import isqrt

def main():
    # Restoring the original precision is unnecessary in this standalone process.
    h.bits=4096
    h.S=S=1<<h.bits
    h.zero=h.atom(0);h.one=h.atom(1)
    h.pi=h.atan_inv(5).by(16)-h.atan_inv(239).by(4)
    h.root=h.Ball(isqrt((-h.D)<<(2*h.bits)),0,1)
    signs={form:(-1)**k for k,form in powers()}
    assert len(signs)==242
    total=h.zero
    for a,b,c in h.reduced_forms(h.D):
        s=signs[a,b,c]
        assert s%193==pow(a,96,193)
        if b<0:continue
        z=h.jvalue(a,b)-h.atom(1728)
        if a==b or a==c or b==0:
            assert abs(z.y)<=z.r
        else:
            assert signs[a,-b,c]==s
            s*=2
        total=total+h.Ball(z.x,0,z.r).by(s)
    v=total*h.Ball(isqrt(193*S*S),0,1).inv()
    C=(v.x+S//2)//S
    assert v.r<S//2 and abs(v.x-C*S)<=v.r and not v.y and C%41==25
    assert C%1331==605 and C%1681==148
    print('C in alternating CM sum C*sqrt(193)')
    print(C)
    print('C mod 41, C mod 41^2, C mod 11, upper bound exponent for radius', C%41,C%1681,C%11,v.r.bit_length()-h.bits)
    print("C mod 11^3, C/121 mod 11", C%1331, C//121%11)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    main()
