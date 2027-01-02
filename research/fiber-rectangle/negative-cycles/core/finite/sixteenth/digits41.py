"""Compare the base-p rule with a direct Newton hull. Pure Python 3.10+."""
from collections import Counter
from fractions import Fraction

p = 41

def digit_rule(a):
    out = Counter()
    digits = []
    while a:
        digits.append(a % p)
        a //= p
    for i, d in enumerate(digits):
        if d >= 2:
            s = Fraction(p**i-1,(p-1)*p**i)
            out[(1+s)/2] += (d-d%2)*p**i
        if i and sum(digits[i:])%2:
            eps = (-1)**digits[i-1]
            n = (p-eps)*p**(i-1)
            s = Fraction(1,p-1) + Fraction(p-2+eps,(p-1)*n)
            out[(1+s)/2] += n
    assert sum(out.values()) + sum(digits)%2 == sum(x*p**i for i,x in enumerate(digits))
    return out

def direct(a):
    def vf(n):
        t = 0
        while n:
            n //= p
            t += n
        return t
    pts = []
    va = vf(a)
    for ell in range(a%2,a+1,2):
        h = 2*(va-vf(ell)-vf((a-ell)//2))
        while len(pts)>1:
            x,y = pts[-2]
            u,v = pts[-1]
            if (v-y)*(ell-u) < (h-v)*(u-x):
                break
            pts.pop()
        pts.append((ell,h))
    out = Counter()
    for (x,y),(u,v) in zip(pts,pts[1:]):
        s = Fraction(y-v,u-x)
        assert 0 <= s < 1
        out[(1+s)/2] += u-x
    return out

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    cases = sorted(set(range(4001)) | {p**i+j for i in (2,3,4) for j in (-1,0,1)})
    for a in cases:
        expected = direct(a)
        assert expected == digit_rule(a), (a,expected,digit_rule(a))
    print('Direct hull matches base-41 rule for 0..4000 and 41^i + {-1,0,1}, i = 2,3,4')
    print('a: valuation x multiplicity; inner roots')
    for a in [39,40,41,42,43,44,82,83,1681,1682,1722,1723,68921,68922,2825761]:
        line = ', '.join(f'{v} x {n}' for v,n in sorted(digit_rule(a).items()))
        print(f'{a}: {line}; {a%2}')
