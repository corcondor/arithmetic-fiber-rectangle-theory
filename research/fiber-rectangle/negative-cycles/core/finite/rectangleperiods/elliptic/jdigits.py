"""Exact regression checks for jdigits.md. Standard Python 3.10+."""
from math import comb, factorial
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Enable assertions")


def mul(x, y):
    return [sum(x[i] * y[n - i] for i in range(n + 1)) for n in range(len(x))]


def inv(x):
    assert x[0] == 1
    y = [1]
    for n in range(1, len(x)):
        y.append(-sum(x[i]*y[n-i] for i in range(1, n+1)))
    return y


def sub(x, y):
    return [a - b for a, b in zip(x, y)]


def power(x, n):
    y = [1] + [0] * (len(x)-1)
    for _ in range(n):
        y = mul(x, y)
    return y


def jet(d, e, alpha, beta):
    def phi(x, y):
        z = [a+b for a,b in zip(x,y)]
        return sub(mul(sub(power(x,d), power(y,d)), sub(power(z,e), power(y,e))),
                   mul(sub(power(x,e), power(y,e)), sub(power(z,d), power(y,d))))
    v = [[i, i*i*alpha, i**3*beta] for i in range(4)]
    out = [0, 0, 0]
    for i in range(4):
        dx = sub(power(sub(v[i], v[i-1]),d), power(sub(v[(i+1)%4], v[i]),d))
        a,b,c = v[:i]+v[i+1:]
        add = mul(dx, phi(sub(b,a), sub(c,b)))
        out = [a+b for a,b in zip(out, add)]
    assert out[:2] == [0, 0]
    return out[2]


for a,b in [(3,5),(3,7),(5,3),(5,7)]:
    d,e = a-1,b-1
    L = jet(d,e,1,2)
    K = jet(d,e,0,1)
    assert jet(d,e,1,-1) == L-3*K
    assert K == 6*(d*(2**d-1)*(3**e-1)-2*d*(3**d-1)*(2**e-1)+e*(2**d-1)*(3**d-1))
    print((a,b), L, K, Fraction(L,3*K))


def digit_product(n, weights):
    if n < 0:
        return 0
    z = 1
    while n:
        n, r = divmod(n,7)
        z = z*weights[r] % 7
    return z


def D(n):
    return digit_product(n, [1,6,3,0,5,5,1])


def E(n):
    return digit_product(n, [1,2,6,6,0,0,0])


def four_H(m):
    q,r = divmod(m+1,7)
    return -[1,5,5,3,4,0,0][r]*E(q)-[1,0,4,4,1,5,2][r]*D(q)-[5,3,3,0,0,0,0][r]*D(q-1)


def v2(x):
    assert isinstance(x,int) and x != 0
    return (x & -x).bit_length()-1


def v2H(m):
    return (m+1).bit_count()-1 if m%2 else m.bit_count()+1+v2(m-2)


def normalized(m):
    R = Fraction(4*m-2, m+1)
    S = R - 6 + Fraction(2**m*14*(m-2),m+1)
    A = Fraction(1)
    for k in range(1,m+1):
        A *= Fraction(m-k+1,2*m-2*k-1)
        S -= 2*(C[k]+3*C[k-1])*A
    return S


N = 350
C = [comb(2*i,i)//(i+1) for i in range(N+1)]
one = [1]+[0]*N
eta = sub(one, mul(C, inv([2**i*c for i,c in enumerate(C)])))
z = mul(eta,eta)
H = sub(mul(power([3]+z[1:],3), power(inv(sub(one,z)),2)), [27]+[0]*N)
for m in range(3,N+1):
    h = H[m-1]
    assert h > 0 and v2(h) == v2H(m)
    assert (4*h-four_H(m))%7 == 0
    q = m+1
    z3 = zplus = 0
    while q:
        q, d = divmod(q, 7)
        z3 += d == 3
        zplus += d > 3
    assert h % (7**max(0,(min(z3,zplus)-1)//2)) == 0
    if m < 64 or m%49 in (0,13,29,48):
        assert Fraction(h,C[m-1]) == normalized(m)
    if m%7 == 0:
        k = m//7
        assert (4*h+5*E(k)+3*D(k-1))%7 == 0
    if (m+1)%49 == 0:
        k = (m+1)//49
        assert (4*h+E(k)+D(k)+5*D(k-1))%7 == 0
    if m%49 in (13,29):
        k = m//49
        assert (4*h-(E(k)+2*D(k) if m%49==13 else D(k)))%7 == 0
print("Catalan j, finite sum, exact 2-adic order and mod 7 digit tests PASS")


def Lvalues(n):
    # Integer bracket recurrence in rectangleperiods/check.py for (3,5).
    g = [0,1]
    for m in range(2,n+1):
        g.append(sum(4*comb(m-2,i-1)*i*i*(m-3*i)*g[i]*g[m-i] for i in range(1,m)))
    h = [k**4*g[k] for k in range(1,n+1)]
    for r in range(1,n+1):
        yield h[0]
        u = h[1:]
        for j in range(len(u)):
            M = r+j+1
            for k in range(j+1):
                i,l = r+k,j-k+1
                u[j] += 4*comb(j,k)*i*(2*M*M-l*l)*h[k]*g[l]
        h = u


for m,L in enumerate(Lvalues(64),1):
    if m < 5 or m%8 or 2*v2(m)+1 < m.bit_length()-1:
        continue
    A = 12*(3*m-4)*(m+1)*factorial(m-1)**3
    T = -Fraction(A*H[m-1],162*(2**(m-2)-1))
    w = v2(T.numerator)-v2(T.denominator)
    assert v2(L)-w == 2*(v2(m)+m.bit_count()-4)
    if m in (8,16,32,64):
        print("m =",m,"v2(T) =",w,"v2(L) =",v2(L))


# A section operation modulo 7**t, independent of the formula modulo 7 above.
from functools import cache


@cache
def section_powers(P,t):
    p = 7**t
    M = 7**(t-1)
    def poly_power(k):
        y = [1]
        for _ in range(k):
            out = [0]*(len(y)+len(P)-1)
            for i,x in enumerate(y):
                for j,c in enumerate(P):
                    out[i+j] = (out[i+j]+x*c)%p
            y = out
        return tuple(y)
    return poly_power((M+1)//2), poly_power(3*M)


def sqrt_coeff(P,n,t):
    # Numerator of degree <= 2*(M+1)//2 over P**(M/2).
    N,B = section_powers(P,t)
    while n:
        n,r = divmod(n,7)
        N = [sum(N[i]*B[j-i] for i in range(max(0,j-len(B)+1),min(j+1,len(N)))) % (7**t)
             for j in range(r,len(N)+len(B)-1,7)]
        if not N:
            return 0
    return N[0] if N else 0


def Hmod(m,t):
    n = m+1
    a,b,ab = (1,-4), (1,-8), (1,-12,32)
    return sum(u*sqrt_coeff(P,n,t)+v*sqrt_coeff(P,n-1,t)
               for P,u,v in [(a,-1,14),(b,-7,28),(ab,-1,-6)]) * pow(4,-1,7**t) % (7**t)


for m in (3,4,10,13,29,31,48,49,155,211,302):
    for t in (1,2,3):
        assert Hmod(m,t) == H[m-1] % (7**t)
for t in (1,2,3):
    m = int("34"*(2*t+1),7)-1
    assert Hmod(m,t) == 0
print("Section test modulo 7, 49, 343 and mixed digit words PASS")
