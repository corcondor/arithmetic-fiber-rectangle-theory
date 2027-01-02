"""Checks from the unrescaled bracket recurrence, independent of proof.py."""
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")


def values(a, b, n):
    d, e = a - 1, b - 1
    g = [0, 1]
    for m in range(2, n + 1):
        g.append(sum(
            2 * comb(m - 2, i - 1) * i**d * (2*(m-i) - (d+2)*i) * g[i] * g[m-i]
            for i in range(1, m)
        ))
    h = [k**e*g[k] for k in range(1, n+1)]
    out = [h[0]]
    for r in range(1, n):
        tmp = h[1:]
        for p in range(len(tmp)):
            M = r + p + 1
            for j in range(p + 1):
                i, l = r + j, p - j + 1
                c = (d+2)*i*M**d - 2*i*l**d + (e-d-2)*l*(M**d-l**d)
                tmp[p] += 2*comb(p, j)*c*h[j]*g[l]
        h = tmp
        out.append(h[0])
    return out


def v(n):
    return (n & -n).bit_length() - 1 if n else float("inf")


base = values(3, 5, 32)
assert base[:4] == [1, -36, 1728, 144000]
assert v(base[8]) == 26
print("m = 9, a = 3, b = 5. Valuation", v(base[8]), "instead of", 3*8)
tests = 0
for a in (3, 7, 11, 15, 19, 23, 27, 31, 35, 39, 67):
    for b in range(5, 34, 4):
        for m, z in enumerate(values(a, b, 32), 1):
            h = (a+1)*m + b - a
            if m >= 2 and v(h-2) >= max(2, m.bit_length()-1):
                assert v(z) == 3*(m-1)-v(m), (a,b,m)
                tests += 1
print(tests, "eligible cases checked by the unrescaled recurrence")
for m in range(2, 33):
    k = -m % (1 << max(0, m.bit_length()-3))
    b = 5 + 4*k
    z = values(3, b, m)[-1]
    assert v(z) == 3*(m-1)-v(m)
    assert 4*k < m
    if m <= 16:
        print("m =", m, "b =", b, "h =", 4*m+b-3, "v2(L) =", v(z))

