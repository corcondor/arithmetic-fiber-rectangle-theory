"""Arbitrary-offset ternary certificate. Run alongside reflection.py."""
from reflection import tower, interpolate
from weighted3 import P as Poly, z, t as b

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')

# Polynomial exponent lambda is encoded as b^4. Ordinary b-degree <= 3.
lam = b**4
one = Poly(1)
w = 1+z


def D(f, s=0):
    return f.D()+s*f


def T(f, s=0):
    return w**2*D(f,s)


def P(f, j=0, s=0):
    u = D(f,s)
    return u-z*D(D(u,s-1),s-j)


def H(f, u):
    y = z*w**2*u
    return ((2-b)*y*T(T(T(f)))+(4-2*b)*T(y,lam)*T(T(f))
            +T(T(y,lam),lam)*T(f))


def R(f, u):
    return P(H(f,u),b,lam)-H(f,P(u,b+1,lam))


def RR(f, u):
    return P(R(f,u),b,lam)-R(f,P(u,b+1,lam))


def operators():
    for f in [one,z,z**2]:
        check = H(P(P(f)),one)+R(P(f),one)+RR(f,one)-H(f,one)
        assert not check
    # Gauge relation, after Y=z*u/w and multiplication by (1+z^3)^4.
    n = 1+z**3
    x, W, J = z*n, z*w**2, z
    y = z*w**2
    a = T(y,lam)
    check = ((1-J)*a*n**2+2*x*T(T(a,lam),lam)+(b-1)*W*T(a,lam)*n
             -(b-2)*T(J)*y*n**2-y*(P(one,b+1,lam)+1)*n**3)
    assert not check
    print("Ternary jet gauge and off-diagonal operator identities PASS")


def derivative():
    depths = range(2,27,3)
    data = {m:[] for m in depths}
    for c in range(1,56):
        base = list(tower(26,c,2-2*c))
        lift = list(tower(26,c,5-2*c))
        for m in depths:
            data[m].append(lift[m-1][1]-base[m-1][1])
    for m in depths:
        co = interpolate(data[m][:2*m+3])
        power = 3**(1+(m-1)//3)
        assert all(x%power == 0 for x in co)
        u = [(x//power)%3 for x in co]
        j = max(i for i,a in enumerate(u) if a)
        print(f"m={m:2} derivative degree {j:2} leading residue {u[j]}")


if __name__ == '__main__':
    operators()
    derivative()
