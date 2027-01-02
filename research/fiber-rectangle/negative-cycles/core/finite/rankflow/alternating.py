"""Alternating branch by direct deletion, intervals, and tangent derivatives."""
from math import comb
from linear import literal, first


def recurrence(n):
    g = [0, 1]
    h = [0, 1]
    for m in range(2, n+1):
        value = sum(comb(m-2, i-1)*(i % 2)*(m-i)*g[i]*g[m-i]
                    for i in range(1, m))
        g.append(value)
        h.append((m % 2)*value)
    for k in range(1, n):
        out = [0]*(k+1)
        for m in range(k+1, n+1):
            p = m-k-1
            out.append(h[m]+sum(comb(p, i-k)*h[i]*g[m-i]*
                                ((2*(m-i)-i)*((m-i) % 2)-2*(m-i)*(m % 2))
                                for i in range(k, m)))
        h = out
        yield h[k+1]*4**k


def tangent(n):
    v = [1]+[0]*(n+1)
    for m in range(2, n+1):
        v = [0]+[j*(v[j-1]+v[j+1]) for j in range(1, n+1)]+[0]
        l = m//2
        if m % 2 == 0:
            c = 2*sum(4**j*comb(l+j, 2*j+1)*v[2*j+1] for j in range(l))
            divisor = m
        else:
            c = sum(4**j*comb(l+j, 2*j)*v[2*j] for j in range(l+1))
            divisor = 1-m
        assert c > 0 and (4**(m-1)*c) % divisor == 0
        yield (4**(m-1)*c)//divisor


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    def v2(t):
        return (t & -t).bit_length()-1

    def sg(i):
        return (-1)**i

    for m, (x, y) in enumerate(zip(recurrence(120), tangent(120), strict=True), 2):
        assert x == y and (-1)**m*x > 0
        assert v2(y) == 3*m-3-v2(m)
        if m <= 10:
            series = literal(m, sg, m+2)
            assert first(series) == m-1 and series[m-1] == y
            print("depth", m, "coefficient", y, "v2", v2(y))
    print("literal deletion to 10, interval and tangent to", m)
    print("PASS")


if __name__ == "__main__":
    main()
