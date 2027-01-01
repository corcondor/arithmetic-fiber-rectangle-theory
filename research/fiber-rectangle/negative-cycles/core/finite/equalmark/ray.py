"""Check the two constants for the disc through zero, using tern02."""
from tern02 import Ulift, g, dx, invd, beta, divz
if not __debug__:
    raise RuntimeError("Assertions required.")
U0=Ulift(0)
R0=dx*invd*divz(U0)
B0=beta*g(0,U0)*dx*invd
s=sum(c for i,c in B0.items() if i<0)
assert R0[-1]%9==6
assert s%27==18 and sum(B0.values())%27==0
print("r_0 mod 9", R0[-1]%9, "negative part mod 27", s%27)
print("B_0 mod 27",sorted((i,c%27) for i,c in B0.items() if c%27))
