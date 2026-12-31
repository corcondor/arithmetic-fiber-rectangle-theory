"""Lower real endpoint for the oscillation theorem. No coefficient data."""
from flint import arb
from action import start, extend

if not __debug__:
    raise RuntimeError("Enable assertions")

state = start()
for step in range(280):
    state = extend(*state, -arb(1)/256)
    assert state[1].real > 0
u, rho, v, w, inc = state
q = inc.real + arb("1.0320321794267 +/- 4e-14")
assert u.real == -arb(35)/32
assert q < -arb("1.70")
print("u =",u)
print("rho =",rho.real)
print("Q =",q)
print("Q < -1.70")
