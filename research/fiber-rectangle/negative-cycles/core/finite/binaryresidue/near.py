"""Binary jet certificate and interpolation exponents. See near.md."""
from fractions import Fraction
from math import comb
from digits import jets
from series import val


def independent(d, coeff, bits):
    """Find columns in a restricted-series jet by integral row operations."""
    M = 1 << bits
    n = len(coeff)+3
    lam = [0]*n
    for j, t in enumerate(coeff):
        lam[j+2] += 2*t
        lam[j+3] += 2*t
    powers = [[1]+[0]*(n-1)]
    for j in range(d):
        x = powers[-1]
        powers.append([sum(a*b for a,b in zip(x,lam[k::-1])) % M for k in range(n)])
    rows = [[0]*i+powers[h-i][:n-i] for h in range(d+1) for i in range(h+1)]
    pivots = []
    for a in range(len(rows)):
        v,k,j = min((val(t),l,p) for l,row in enumerate(rows[a:],a)
                     for p,t in enumerate(row))
        assert v < bits
        rows[a], rows[k] = rows[k], rows[a]
        x = rows[a]
        unit = pow(x[j] >> v, -1, M)
        u = [t*unit % M for t in x]
        assert u[j] == 1 << v
        for h in range(a+1,len(rows)):
            assert rows[h][j] % (1 << v) == 0
            b = rows[h][j] >> v
            if b:
                rows[h] = [(q-b*t) % M for q,t in zip(rows[h],u)]
            assert rows[h][j] == 0
        pivots.append((v,j))
    return pivots


def hilbert(d,n):
    count, total = 0,0
    for i in range(n+1):
        count += min(i+1,d)
        total += i*min(i+1,d)
    return count, total, Fraction(total,comb(count,2))


def run():
    # Same input as the older degree eleven calculation, smaller prefix.
    size,bits = 105,95
    coeff = jets(size,bits)
    old = jets()
    assert all((x-y) % (1<<84) == 0 for x,y in zip(coeff,old))
    assert all(not k for k in old[size:])
    d = 12
    p = independent(d,coeff,bits)
    print("samples, bits, degree, rank",size,bits,d,len(p))
    print("binary pivots",*(v for v,_ in p))
    print("pivot columns numbered from zero",*(k for _,k in p))
    assert len(p) == comb(d+2,2) == 91
    assert max(v for v,_ in p) == 84
    assert max(k for _,k in p) == 92
    cap = max(i for i in range(150) if 7*(i-3)+18+8 < 8*85)
    print("degree cap of Lambda mod 2^85",cap)
    assert cap == 96
    print("cutoff, dimension, total degree, exponent")
    for n in (12,13,20,40,64,100,256,1024):
        print(n,*hilbert(d+1,n))
    assert hilbert(13,12)==(91,728,Fraction(8,45))
    assert hilbert(13,1024)[2] < Fraction(2,25)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    run()
