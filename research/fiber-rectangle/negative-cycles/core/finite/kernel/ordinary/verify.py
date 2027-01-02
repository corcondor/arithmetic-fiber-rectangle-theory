"""Jacobi comparisons in two indeterminates, and independent small dimensions."""
from sympy import symbols, factor, simplify, mobius, divisors, binomial, gcd
if not __debug__:
    raise RuntimeError("Assertions required")

def b(x,y):
    i,j = x
    k,l = y
    return i*(l-2)-k*(j-2)

def sub(x,y):
    return (x[0]-y[0],x[1]-y[1])

u,t = (1,0),(0,1)
r,d = z = symbols("r d")
C = {u:0,t:1}

def from_leaf(x,a):
    q,y = sub(x,a),sub(z,x)
    return factor((C[a]*b(q,y)-C[q]*b(a,y))/b(a,q))

for x in [(1,1),(2,1),(1,2),(2,2),(1,3),(3,1)]:
    candidates = [from_leaf(x,a) for a in (u,t) if sub(x,a) in C]
    C[x] = candidates[0]
    assert all(simplify(v-C[x])==0 for v in candidates)
assert (C[2,1]+C[1,2]).subs({r:3,d:3}) == -15
h = d+2*r
for x,expr in [((2,3),r*(h-4)*(d*r+2*r*r-12*r+6)/12),
               ((3,2),(h-6)*(h-4)*(d*r+6*d+2*r*r-8*r-30)/72)]:
    delta = factor(from_leaf(x,t)-from_leaf(x,u))
    assert simplify(delta-expr)==0
    print(x,delta)
def witt(i,j):
    return sum(mobius(k)*binomial((i+j)//k,i//k)
               for k in divisors(gcd(i,j)))/(i+j)
assert [witt(*x) for x in ((3,4),(4,3),(2,4),(3,3))] == [5,5,2,3]
assert all(witt(2,j)==(j+1)//2 for j in range(1,51))
print("Jacobi obstructions and small Witt dimensions OK")
