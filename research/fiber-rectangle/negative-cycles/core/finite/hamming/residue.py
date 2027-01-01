"""The two-adic logarithmic residues R(m), using only Laurent polynomials."""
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

if __name__ == "__main__":
    R, U, S, T = (residue(16, m) for m in (0, 256, -1, 63))
    print("R(0), R(256), R(-1), R(63) mod 2^16 =", R, U, S, T)
    assert R == 33940 and U == 50324 and S == 36468 and T == 28276
    assert (U-R)//256 % 256 == 64
    assert (S-T) % (2**12) == 0
    print("First possible odd cofactor from the mod 2^14 test =",
          next(j for j in range(1, 2**14, 2) if (2*S-1)*j % (2**14) < j))
