"""Exact expansion of the shifted tail determinant through 1/s^6.
Only rational polynomial arithmetic. No L_m samples or asymptotic fitting.
Run with python3 -B tail_coefficients.py (assertions enabled).
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions")
M = 6


def triples(n):
    for i in range(n + 1):
        for j in range(n - i + 1):
            yield i, j, n - i - j


# Velocity recurrence in Part IX, then reciprocal of (W/x)^3.
v = [F(1)]
for n in range(1, M // 2 + 1):
    v.append(-sum(F((j+k+2)*(2*j+2*k+1), 2) * v[i]*v[j]*v[k]
                  for i, j, k in triples(n-1)))
u = [sum(v[i]*v[j]*v[k] for i, j, k in triples(n)) for n in range(len(v))]
a = [F(1)]
for n in range(1, len(v)):
    a.append(-sum(u[k]*a[n-k] for k in range(1,n+1)))
assert a == [1, 3, -24, 577]

bernoulli = [F(1)]
for n in range(1, M + 1):
    bernoulli.append(-sum(comb(n+1,j)*bernoulli[j] for j in range(n))/(n+1))


def shapes(n):
    # Each increment d_r + 1 - d_{r+1} is nonnegative, sum n.
    # Translate the minimum to 0. Starting positions are retained.
    for increments in product(range(n+1), repeat=n):
        if sum(increments) != n:
            continue
        offsets = [0]
        for k in increments[:-1]:
            offsets.append(offsets[-1] + 1 - k)
        low = min(offsets)
        yield [d-low for d in offsets], prod(a[k] for k in increments)


def multiply_site(poly, d, degree):
    # Keys (k,p,b) encode h^k y^p/(1+y)^b.
    # Multiply by (y+d*h)/(2*(1+y+d*h)^2*(1+y+(d+1)*h)).
    ans = {}
    for (k,p,b), f in poly.items():
        for j in range(degree-k+1):
            for l in range(degree-k-j+1):
                g = f * F((-1)**(j+l)*(j+1)*d**j*(d+1)**l, 2)
                for step, factor in [(0,1), (1,d)]:
                    key = (k+j+l+step, p+1-step, b+3+j+l)
                    if factor and key[0] <= degree:
                        ans[key] = ans.get(key,0) + factor*g
    return ans


def trace_contribution(n):
    shift = 2*n-1
    ans = [F(0)] * (M+1)
    for offsets, weight in shapes(n):
        terms = {(0,0,0): F((-1)**(n+1), n) * weight}
        for d in offsets:
            terms = multiply_site(terms, d, M-shift)
        for (k,p,b), f in terms.items():
            i = shift + k
            # Integral over [0,infinity), then Euler--Maclaurin at 0.
            ans[i] += f * F(factorial(p)*factorial(b-p-2), factorial(b-1))
            if i+1 <= M and p == 0:
                ans[i+1] -= f/2
            for r in range(2, M-i+1, 2):
                z = r-1-p
                if z >= 0:
                    ans[i+r] -= f * bernoulli[r] * (-1)**z * comb(b+z-1,z) / r
    return ans


log_tail = [F(0)]*(M+1)
for n in range(1, (M+1)//2+1):
    row = trace_contribution(n)
    print("log T, trace order", n, ":", *row[1:])
    log_tail = [x+y for x,y in zip(log_tail, row)]

tail = [F(1)]
for n in range(1,M+1):
    tail.append(sum(j*log_tail[j]*tail[n-j] for j in range(1,n+1))/n)

assert log_tail[1:] == list(map(F, "3/4 -1/4 13/80 -9/80 89/1120 -5/96".split()))
assert tail[1:] == list(map(F, "3/4 1/32 29/640 -169/10240 459/57344 14859/11468800".split()))
print("log T, degrees 1..6:", *log_tail[1:])
print("T, degrees 1..6:", *tail[1:])
