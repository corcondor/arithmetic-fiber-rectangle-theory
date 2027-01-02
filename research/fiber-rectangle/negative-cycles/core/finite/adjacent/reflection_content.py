"""Check the binary polynomial formulas and the ternary content assertions."""
from math import comb, gcd
from reflection import tower, interpolate, divide, split, value

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def verify(m):
    def physical(c):
        a, f = list(tower(m, c, 2-2*c))[-1]
        y, rem = divmod(c*a+f, c*(c+m))
        assert not rem
        return y

    p = interpolate(physical(c) for c in range(1,2*m+2))
    a = value(p, 1)
    E,T = split(divide([-a]+p,1),m)
    r = m//2
    pred = [0]*m
    if m%2 == 0:
        for i in range(r):
            pred[r+i] = comb(r-1,i)%2
    elif r%2 == 1:
        h = (r-1)//2
        for i in range(h+1):
            pred[1+h+3*i] = comb(h,i)%2
    assert [t%2 for t in T] == pred
    g = gcd(*T)
    assert (g%2 == 0) == (m%4 == 1)
    b = 2 if m%4 == 1 else 1
    if m%3 != 2:
        e = (m-1)//3
        assert g%(3**e) == 0 and g%(3**(e+1)) != 0
        b *= 3**e
    d = 2*m-1
    assert (value(p,-m)-3*a)%(d*(m+1)**2*b//gcd(m,b)) == 0
    assert (value(p,1-m)-a)%(d*m*b) == 0
    u = (m+1)*value(p,-m-1)-2*(m+2)*value(p,2)+(m+3)*a
    assert u%(d*(m+2)*(m+3)*b) == 0


if __name__ == '__main__':
    for m in range(2,20):
        verify(m)
    print("Reflection content, binary formulas and strengthened congruences PASS")
