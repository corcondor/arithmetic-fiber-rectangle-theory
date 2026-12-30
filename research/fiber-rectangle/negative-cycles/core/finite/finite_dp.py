"""Independent finite-size checks of two extensions of the parity pair in soliton.tex.

Python 3.10+, standard library.  Run: python finite_dp.py
The column DP encloses the exact finite ratios using integer bounds.
Printed asymptotic subtractions (pi) and extrapolations are diagnostics.
"""
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import product
from math import factorial, prod

PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")
SCALE = 10**55


def histogram(h, sign, N, mixed):
    # All parity columns once, then one all-minus column, then opposite pairs.
    # Every balanced s gives the same parity histogram. For mixed padding v
    # has one minus and all other entries plus, so {s.v,s.(-v)}={-2,2}.
    assert N % 2 and N > 2*h and N >= 2**(h-1)+1
    hist = Counter(sum(col[:h//2])-sum(col[h//2:])
                   for col in product((-1, 1), repeat=h) if prod(col)==sign)
    k = (N-2**(h-1)-1)//2
    hist[0] += 1
    if mixed:
        hist[-2] += k
        hist[2] += k
    else:
        hist[0] += 2*k
    assert sum(hist.values()) == N and sum(x*k for x,k in hist.items()) == 0
    return +hist


def bounds(hist, scale=SCALE):
    """Directed rounding with Python integers; the most common count is streamed."""
    N = sum(hist.values())
    labels = sorted(hist, key=hist.get, reverse=True)
    sizes = [hist[x]+1 for x in labels]
    stream = labels[0]
    stride = [prod(sizes[j+1:]) for j in range(len(labels))]
    info = []
    for i, counts in enumerate(product(*(range(t) for t in sizes[1:]))):
        edges = [(i-d,k) for k,d in zip(counts,stride[1:]) if k]
        info.append((i, sum(counts), sum(v*k for v,k in zip(labels[1:],counts)), edges))
    # Conditional on the last label, f(c)=(N-t)*sum_x c_x f(c-e_x)/
    # (t*(N-t)+sum_x x*c_x).  At the final step replace the factor by 1/N.
    # All weights are positive, so floor and ceiling commute with enclosure.
    lo, hi = [0]*len(info), [0]*len(info)
    for j in range(sizes[0]):
        for i,n,b,edges in info:
            t = n+j
            if t == 0:
                lo[i] = hi[i] = scale
                continue
            l,r = j*lo[i], j*hi[i]
            for a,k in edges:
                l += k*lo[a]
                r += k*hi[a]
            d,f = (t*(N-t)+b+j*stream, N-t) if t<N else (N,1)
            assert d>0
            lo[i] = l*f//d
            hi[i] = (r*f+d-1)//d
    return lo[-1],hi[-1]


def finite(h,N,mixed):
    p,q = [histogram(h,s,N,mixed) for s in (1,-1)]
    nu = Fraction(sum(x*x*n for H in (p,q) for x,n in H.items()),2*N)
    assert nu == Fraction(h*2**(h-1)+4*int(mixed)*(N-2**(h-1)-1),N)
    pos,neg = bounds(p),bounds(q)
    db = 2**(h-1)*factorial(h-1)*factorial(h//2-1)
    factor = Fraction(N**h,SCALE*db)
    lower,upper = (pos[0]-neg[1])*factor, (pos[1]-neg[0])*factor
    assert 0 <= (upper-lower)*N < Fraction(1,10**26)
    if (h,N)==(4,9):
        assert lower <= Fraction(3333935119161,246646400000) <= upper
    # Contrast normalized by (gamma_+ + gamma_-)/2 instead of A_N.
    # The map (x,y) -> (x-y)/(x+y) increases with x and decreases with y.
    def contrast(x,y):
        assert x>0 and y>0
        return Fraction(2*N**h*(x-y),db*(x+y))
    u,v = contrast(pos[0],neg[1]),contrast(pos[1],neg[0])
    assert 0 <= (v-u)*N < Fraction(1,10**26)
    return lower,upper,nu,u,v


def extrap(data):
    # Interpolation at 1/N=0. No assumption on remainders in exact checks.
    return sum(y*prod(D(n)/(n-m) for m in data if m!=n) for n,y in data.items())


def dec(x):
    return D(x.numerator)/x.denominator


def main():
    cases = [(2,False,16),(4,False,15),(6,False,12),(2,True,10),(4,True,10)]
    with localcontext() as ctx:
        ctx.prec = 58
        finite(4,9,False)
        for h,mixed,last in cases:
            L = (-1)**(h//2)*4*PI**h/{2:6,4:90,6:945}[h]/factorial(h//2-1)
            print("h",h,"padding","mixed" if mixed else "constant","limit",f"{L:.12f}")
            print("N      R_N               N(R_N-L)         N(R_N-L)-L*zeta(2)*nu_N    N*(contrast-L)")
            raw,adjusted,normalized = {},{},{}
            for j in range(last-5,last+1):
                N = 2**j+1
                low,high,nu,u,v = finite(h,N,mixed)
                R = dec((low+high)/2)
                raw[N] = N*(R-L)
                adjusted[N] = raw[N]-L*PI**2/6*dec(nu)
                normalized[N] = N*(dec((u+v)/2)-L)
                print(f"{N:5} {R:18.12f} {raw[N]:18.12f} {adjusted[N]:18.12f} {normalized[N]:18.12f}",flush=True)
            print("extrapolated raw, adjusted, contrast",f"{extrap(raw):.12f}",f"{extrap(adjusted):.12f}",
                  f"{extrap(normalized):.12f}")


        print("Figure, h=4 constant. Mixed rows are in the table directly above.")
        L = 4*PI**4/90
        print("N N*(R-L) N*(contrast-L)")
        for j in range(5,11):
            N = 2**j+1
            l,r,_,u,v = finite(4,N,False)
            print(N,f"{N*(dec((l+r)/2)-L):.9f}",f"{N*(dec((u+v)/2)-L):.9f}")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    main()
