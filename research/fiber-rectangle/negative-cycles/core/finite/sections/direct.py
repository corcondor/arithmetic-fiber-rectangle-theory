"""Direct extraction in the time coordinate, without the algebraic relation.

A divide-and-conquer convolution computes the trajectory. The final check
tests the complete truncated differential equation, including every entry
not seen by the zero sections. Only python-flint is needed.
"""
from flint import nmod_poly
from states import read
from powers import PERIOD, transform


def time_series(n, p):
    # Compute C=A-1. In a call [l,r) the quadratic contributions for
    # i,j<l have already been inserted for l<=i+j<r.
    a = [0]*n

    def go(l, r):
        if r-l < 58:
            for m in range(l, r):
                b = a[m-1] if m > 1 else 1
                z = a[m] - m*(2*m-1)*b
                lo = max(1,m-l+1)
                z -= 2*sum(a[i]*a[m-i] for i in range(1, min(l,lo)))
                z -= sum(a[i]*a[m-i] for i in range(l,m-l+1))
                a[m] = z % p
            return
        s = (l+r)//2
        go(l, s)
        c = nmod_poly(a[l:s], p)
        f = c*nmod_poly(a[:min(l,r-l)], p)
        g = c*c if r > 2*l else None
        for j in range(s,r):
            a[j] -= 2*int(f[j-l])
            if j >= 2*l:
                a[j] -= int(g[j-2*l])
        go(s,r)
    go(1,n)
    a[0] = 1
    f = nmod_poly(a,p)
    assert (f-f*f).truncate(n) == nmod_poly(
        [0]+[i*(2*i-1)*a[i-1] % p for i in range(1,n)],p)
    return f


def sample(p, length):
    n = p**3*length + 2
    a = time_series(n,p)
    b = a.inverse_series_trunc(n)
    theta = a.derivative().left_shift(1)
    h = (1+2*b*(1+theta)).truncate(n)
    q, rows = read('phys'+str(p), p)
    for s in [1,2,3]:
        got = [int(h[1+k*p**s]) for k in range(1,length+1)]
        assert got == rows[s-1][:length]
        values = [z*pow(10,-1,p) % p for z in transform(got,p)]
        print('p',p,'a',s,'S in the original x coordinate',values)
    print('  equation checked through degree', n-1)


if __name__ == '__main__':
    for p in PERIOD:
        sample(p, 3 if p == 41 else 1)
