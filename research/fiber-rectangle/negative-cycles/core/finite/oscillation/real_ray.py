"""Real continuation past the selected action's real part. Run with python-flint 0.9.0."""
from flint import arb, acb
from zero_path import r0,v0
from action import extend
if not __debug__:
    raise RuntimeError("Enable assertions")
state=(acb(0),acb(r0),acb(v0),acb((4*r0).root(3)),acb(arb("1.0320321794267 +/- 4e-14")))
for _ in range(320):
    state=extend(*state,-arb(11)/3200)
print("Q(-1.1)",state[-1])
assert state[-1].real<arb('-1.73')
