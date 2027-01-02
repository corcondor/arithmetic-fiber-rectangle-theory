"""Finite part of the two highest coefficients theorem. Integer arithmetic only.

A depth k+1, an outer exponent D and an inner exponent E.  Use the
estimate for the real poles where possible. At every remaining input
first try the numerator of the finite difference, then the second
coefficient in the shift recurrence. Only unit divisions are used.
"""
from math import comb
from functools import lru_cache

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')

P = 1000000007


def v2(x):
    assert x
    return (x & -x).bit_length()-1


def bound(k, D):
    # v2((k-1)!) - floor(k/2) - floor(log2 k) - 2(v2(D)-1)
    return (k-1) - (k-1).bit_count() - k//2 - (k.bit_length()-1) - 2*(v2(D)-1)


def real_num(k, D, E):
    return k*D*((1 << E)-1) - ((k+1)*E-D)*((1 << D)-1)


def gap(k, D, E):
    c = real_num(k, D, E)
    if not c:
        return None
    return bound(k, D) - (1+v2(c)-v2(D)-v2((k+1)*(k+2)))


@lru_cache(None)
def powers(t):
    return [pow(n, t, P) for n in range(2, 259)]


@lru_cache(None)
def denominators(D):
    # pow with negative exponent checks the unit hypothesis.
    return [pow(b-1, -1, P) for b in powers(D)]


@lru_cache(None)
def row(t):
    return [(-1)**j * comb(t,j) % P for j in range(t+1)]


def first(k, D, E):
    return sum(a*b*(c-1) for a,b,c in
               zip(row(k), denominators(D), powers(E))) % P


def nextrow(a):
    return [(u-v) % P for u,v in zip(a,a[1:])]


def second(k, D, E):
    # This version uses neither polynomial interpolation nor the
    # decomposition at the four real poles.
    iv = denominators(D)
    x, y = powers(D), powers(E)
    R = [(y[j]-1)*iv[j] % P for j in range(k+1)]
    H = [D*(x[j]+j+2)*iv[j] % P for j in range(k+1)]
    C = R[:]
    B = [E*(y[j]+j+2)*iv[j] % P for j in range(k+1)]
    h = [2*(x[j]-x[0])*iv[j]*iv[j+1] % P for j in range(k)]
    b = [2*(y[j]-y[0])*iv[j]*iv[j+1] % P for j in range(k)]
    # u is a finite sequence, u[j]-u[j+1]=h[j].
    u = [0]
    for a in h:
        u.append((u[-1]-a) % P)
    S = [(b[j]-h[j]*R[j]+u[j]*(R[j]-R[j+1])) % P for j in range(k)]
    for r in range(1,k+1):
        dot = [(u[j]*C[j+1]-u[j+r]*C[j]+S[j]) % P
               for j in range(k+1-r)]
        B = [(B[j]-B[j+1]+((D+2)*r+E-D+H[j+r])*C[j]
              - ((D+2)*r+H[j])*C[j+1]-D*dot[j]
              + (E*h[j] if r==1 else 0)) % P
             for j in range(k+1-r)]
        C = nextrow(C)
        S = nextrow(S)
    assert C == [first(k,D,E)]
    return B[0]


def run():
    cnt = ruled = top = lower = maxk = 0
    exceptional = []
    # In this range also check D=2, for which a separate formula exists.
    for k in range(2,256):
        for D in range(2,6*k,2):
            # 2 <= E < D+k. For E<D, D-E < 3k.
            lo = max(2, 2*((D-3*k)//2+1))
            hi = D+k
            if lo >= hi:
                continue
            n = (hi-1-lo)//2  # includes E=D, which must be removed
            cnt += n
            z = bound(k,D) - 1 + v2(D) + v2((k+1)*(k+2))
            # Only divisibility by 2^z matters here.
            if z > 0:
                mod = 1 << z
                m = mod-1
                u = k*D % mod
                v = ((1 << min(D,z))-1) & m
            for E in range(lo,hi,2):
                if E == D:
                    continue
                if z>0 and (u*((1 << min(E,z))-1)-((k+1)*E-D)*v) & m:
                    ruled += 1
                    continue
                g = gap(k,D,E)
                assert g is None or g<=0
                maxk = max(maxk, k)
                if first(k,D,E):
                    top += 1
                    continue
                y = second(k,D,E)
                assert y, (k,D,E)
                lower += 1
                if E % D or E-D >= k:
                    exceptional.append((k,D,E))
    print('k=2..255, all remaining ordered triples',cnt)
    print('real poles separated',ruled)
    print('first coefficient certified modulo',P,top)
    print('second coefficient certified modulo',P,lower)
    print('largest k requiring modular coefficients',maxk)
    print('second without polynomial ratio', exceptional)
    assert not exceptional and lower == 165
    assert cnt == ruled+top+lower
    print('No simultaneous zeros.')


if __name__ == '__main__':
    run()
