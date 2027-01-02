"""Compute cyclic deletions by an interval recurrence in time jets, at R=0."""
from math import comb

def interval(m,count,prec):
    # coefficients mod 2^prec. Keep lanes wide enough for a product,
    # including the final multiplication by an integer binomial.
    width=2*prec+count.bit_length()+m+2
    mask=(1<<prec)-1
    ones=((1<<(width*count))-1)//((1<<width)-1)
    lanes=mask*ones
    borrow=(mask+1)*ones
    def sub(x,y): return (x+borrow-y)&lanes
    def square(x): return x*x & lanes
    def root(i):
        d=i
        for _ in range(count-1):
            d=(i+(sub(square(d),i)<<width))&lanes
        return d
    y=[root(i) for i in range(m+1)]
    q=[[square(sub(x,z)) for x in y] for z in y]
    cb=[[comb(i,j) for j in range(i+1)] for i in range(m+1)]
    u=[[],[1]*m]
    h=[[],[square(q[i][i+1]) for i in range(m)]]
    for n in range(2,m+1):
        row=[]; obs=[]
        for i in range(m+1-n):
            f=0
            for k in range(1,n):
                f+=cb[n-2][k-1]*(u[k][i]*u[n-k][i+k]&lanes)*sub(q[i][i+k],q[i+k][i+n])
            row.append(f&lanes)
            obs.append((f&lanes)*square(q[i][i+n])&lanes)
        u.append(row);h.append(obs)
    for k in range(1,m):
        nxt=[[]]*(k+1)
        for n in range(k+1,m+1):
            row=[]
            for i in range(m+1-n):
                f=h[n][i]
                for a in range(k,n):
                    l=n-a
                    v=(h[a][i]*u[l][i+a]&lanes)*sub(q[i+a][i+n],q[i][i+n])
                    w=(h[a][i+l]*u[l][i]&lanes)*sub(q[i][i+n],q[i][i+l])
                    f+=cb[n-k-1][a-k]*(v+w)
                row.append(f&lanes)
            nxt.append(row)
        h=nxt
        y=h[k+1][0]
        yield k+1, [(y>>(j*width))&mask for j in range(count)]


def val(x):
    assert x
    return (x & -x).bit_length()-1


def residue(r, N):
    """The coefficients in (1), separating X^l and y X^l."""
    mask = (1 << N)-1

    def mul(a, b):
        w = 0
        while b:
            if b & 1:
                w ^= a
            b >>= 1
            a <<= 1
        return w & mask

    def power(a, n):
        w = 1
        for _ in range(n):
            w = mul(w, a)
        return w

    eta = 0
    i = 1
    while i < N:
        eta |= 1 << i
        i *= 2
    inv = 1
    for _ in range(N):
        inv = 1 ^ mul(eta, inv)
    if r == 1:
        y = mul(power(eta, 2), power(inv, 3))
        return mul(y, eta), y
    v = mul(power(eta, 8*r-7), power(inv, 2*r+1))
    return mul(v, eta), mul(v, 1 ^ eta)


def tests(maximum=16, count=78, prec=72, full=False):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    from pathlib import Path
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"rankflow"))
    import binary
    assert count % 2 == 0
    assert count >= 4*maximum-10
    for m, p in interval(maximum, count, prec):
        t = m-1
        first = t+t//2
        assert first + count//2 < prec
        if m <= 9:
            # Direct recursion on subsets with no time or interval jets.
            assert p == binary.series(m, count, prec)
        assert not any(p[:t]) and p[t]
        if full:
            print("series", m, " ".join(map(str,p)))
        cap = 2*(3*t-val(m)-first)
        reduced = [0, 0]
        for n, x in enumerate(p):
            lo = first+(n+1)//2
            assert not (x % (1 << lo)), (m,n,x)
            if m % 2 or (m >= 6 and n <= cap):
                assert not (x % (2 << lo)), (m,n,x)
            reduced[n%2] |= ((x >> lo) & 1) << (n//2)
        if m % 4 == 0:
            assert tuple(reduced) == residue(m//4, count//2)
            if m >= 8:
                assert val(p[4*m-12]) == 7*m//2-8
        elif m > 2:
            assert reduced == [0,0]
        print("depth", m, "val(L_m)", val(p[t]), "mod 2 even/odd",
              *(hex(x) for x in reduced))
    print("PASS", maximum, count, prec)


if __name__ == "__main__":
    import sys
    tests(*map(int, sys.argv[1:]))
