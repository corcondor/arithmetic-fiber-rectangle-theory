"""Exact adjacent-end tests. Python 3.10+ with assertions.
Poly and residue are the finite Laurent calculation of ../hamming/residue.py.
The lower bounds on witness size use necessary congruences only.
"""
if not __debug__:
    raise RuntimeError("Enable assertions.")
from collections import defaultdict

class Poly(dict):
    def __init__(self, x):
        if isinstance(x,int):
            x={0:x}
        super().__init__({i:a%mod for i,a in x.items() if a%mod})

    def __add__(self, b):
        c=defaultdict(int,self)
        for i,a in Poly(b).items():
            c[i]+=a
        return Poly(c)
    __radd__=__add__

    def __mul__(self, b):
        c=defaultdict(int)
        for j,z in Poly(b).items():
            for i,a in self.items():
                c[i+j]+=a*z
        return Poly(c)
    __rmul__=__mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self,b):
        return self+(-b)

    def __rsub__(self,b):
        return b+(-self)

    def dz(self):
        return Poly({i-1:-i*a for i,a in self.items()})

def residue(bits, m):
    global mod
    mod=2**bits
    y=Poly({1:1})
    z=1-y
    d=Poly(1)
    for _ in range(bits-1):
        d=1+2*z*d
    assert d*(1-2*z)==Poly(1)
    def dx(F):
        return d*F.dz()
    def E(F):
        return y*z*dx(F)
    def lift(B):
        W=z*B
        V=W*dx(W)
        return y+B*V-2*y*W*dx(V)
    B=Poly(1)
    for _ in range(2*bits):
        B=lift(B)
    assert B==lift(B)
    K=z*B*B*B*Poly({-2:1})
    f=2*m*m*(m+1)
    def step(G):
        U=K*G
        H=E(U)+f*U*U
        return 1-2*((3*m*m+2*m)*U-(3*m+1)*H+E(H)+f*U*H)
    G=Poly(1)
    for _ in range(bits):
        G=step(G)
    assert G==step(G)
    return (-(B*B*B*(1-2*z)*G).get(2,0))%mod


def main():
    r0,rm,r63 = (residue(16,n) for n in (0,-1,63))
    assert (r0,rm,r63)==(33940,36468,28276)
    assert (r63-rm)%4096==0
    print("R(0), R(-1), R(63) mod 65536",r0,rm,r63)
    # Since 63+1=64, R'(-1) == 0 mod 64.
    for a,expected in ((7,31),(13,371)):
        best=[]
        for e in (1,2):
            for o in (1,2):
                d=1-2*rm//o
                deriv=(4*rm//o + d*(2*r0//e))%64
                assert deriv==((56,48),(4,44))[e-1][o-1]
                rho=(deriv&-deriv).bit_length()-1
                prec=min(a+rho,16)
                q=2**prec
                ratio=d if e==o else -d
                # The odd residues have positive representatives strictly below q.
                size,j,l=min((max(j,j*ratio%q),j,j*ratio%q) for j in range(1,q,2))
                assert j<q and l%2==1
                print("a >=",a,"ends",e,o,"rho",rho,"bits",prec,"min",size,"pair",j,l)
                best.append(size)
        assert min(best)==expected
    print("PASS")

if __name__=="__main__":
    main()

