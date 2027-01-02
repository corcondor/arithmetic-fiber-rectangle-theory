"""Exact finite checks of the short-interval estimate in Sections 28.4FA--FN.

No finite computation proves the limiting statements.  These tests use free
block widths, so that nontrivial shifts already occur in very small boxes.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, prod
from argparse import ArgumentParser
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python without -O for assertion checks")


def scalar(x, y, M):
    return sum((M - abs(i)) * v * y.get((i, j), 0)
               for (i, j), v in x.items() if abs(i) < M)


def norm(x, M):
    return scalar(x, x, M)


def direct(n, positive=False):
    low = 1 if positive else -n
    v = Counter((a*a+b*b+c*c, 4*a*b*c)
                for a in range(low, n+1)
                for b, c in product(range(-n, n+1), repeat=2))
    return counter_sum(((i-k, j-l), t*u) for (i, j), t in v.items()
                      for (k, l), u in v.items() if abs(i-k) <= 6*n)


def counter_sum(pairs):
    a = Counter()
    for k, v in pairs:
        a[k] += v
    return a


def yz(n):
    # Absolute values of b+c, b-c, including the exact sign multiplicities.
    rows = Counter((abs(b+c), abs(b-c))
                   for b, c in product(range(-n, n+1), repeat=2))
    assert rows == Counter({(y, z): (1+(y != 0)) * (1+(z != 0))
                            for y in range(2*n+1)
                            for z in range((y % 2), 2*n+1-y, 2)})
    return rows


def freq(a, s, y, z):
    d, f = y[0]**2-y[1]**2, z[0]**2-z[1]**2
    p = 4*a*s + 2*s*s + d + f
    assert p % 2 == 0
    return p//2, a*(d-f) + s*(y[0]**2-z[0]**2)


def blocks(n, H, T):
    M = 6*n+1
    full = direct(n)
    near = sum(v*v for (d, j), v in full.items() if abs(d) <= 3*n)
    restricted = sum(v*v for (d, j), v in full.items() if 0 < abs(d) <= 3*n and j)
    other = Path(__file__).resolve().parent.parent / "results" / "near_energy.txt"
    if other.exists():
        old = {int(k[0]):int(k[6]) for k in (r.split() for r in other.read_text().splitlines()[1:]) if k}
        assert old[n] == restricted
    assert near*M <= 2*norm(full, M)
    X = direct(n, True)
    D, U0, U1 = Counter(), Counter(), Counter()
    sub = defaultdict(Counter)
    row = defaultdict(Counter)
    entire = Counter()
    points = yz(n)
    for a in range(1, n+1):
        for k in range(1, n+1):
            s = k-a
            for (y1, z1), c1 in points.items():
                for (y2, z2), c2 in points.items():
                    d, j = freq(a, s, (y1, y2), (z1, z2))
                    if abs(d) >= M:
                        continue
                    c = c1*c2
                    entire[d, j] += c
                    if (a-1)//H != (k-1)//H:
                        continue
                    if s == 0:
                        D[d, j] += c
                    elif y1 == y2 or z1 == z2:
                        U0[d, j] += c
                    else:
                        U1[d, j] += c
                        sub[s, (a-1)//T][d, j] += c
                        row[a, s][d, j] += c
    assert X == entire
    E = norm(X, M)
    assert E <= ((n+H-1)//H)*scalar(D+U0+U1, X, M)
    assert scalar(D, X, M) == M*D[0, 0]*X[0, 0]+scalar(D-Counter({(0, 0):D[0, 0]}), X, M)
    assert norm(U1, M) <= len(sub)*sum(norm(c, M) for c in sub.values())
    raw = 0
    shifts = Counter()
    for (a, s), val in row.items():
        for t in range(1-T, T):
            other = row.get((a+t, s), {})
            z = sum(m*other.get(key, 0) for key, m in val.items())
            shifts[s, t] += z
            if (a-1)//T == (a+t-1)//T:
                raw += z
    for (s,t), m in shifts.items():
        assert m <= shifts[s, 0]
    assert sum(norm(c, M) for c in sub.values()) <= M*raw <= M*sum(shifts.values())
    print("kernel", n, H, T, "E9", restricted, "incl zeros", near, "M*Fejer", norm(full, M),
          "positive", E, "shifts", raw, sum(shifts.values()), flush=True)


def components(y):
    i, j, k, l = y
    d, dp, w = i*i-j*j, k*k-l*l, i*i-k*k
    return d, dp, d-dp, w


def triple(a, y, z):
    assert (y+z)%2 == 0
    b, c = (y+z)//2, (y-z)//2
    return a*a+b*b+c*c, 4*a*b*c


def check_entry(a, s, t, y, z):
    d, dp, L, w = components(y)
    f, fp, r, v = components(z)
    Ly, Lz = t*dp-s*w, t*fp-s*v
    w1, w2, w3, w4 = map(triple, (a+s,a,a+t+s,a+t), y,z)
    delta, tau = (w1[i]-w2[i] for i in range(2))
    assert (delta, tau) == freq(a, s, y, z)
    assert 2*(delta-w3[0]+w4[0]) == L+r-4*s*t
    assert tau-w3[1]+w4[1] == a*(L-r)-Ly+Lz
    if L+r != 4*s*t or (delta,tau) != (w3[0]-w4[0], w3[1]-w4[1]):
        return False
    u = L-2*s*t
    assert 2*u*a == Ly-Lz and r-2*s*t == -u
    assert (4*a*s+2*s*s+d+f)*u == (d+f+2*s*s)*u+2*s*(Ly-Lz)
    if u:
        assert Ly%(2*abs(u)) == Lz%(2*abs(u))
        assert (Ly-Lz)//(2*u) == a
    if not t:
        p, q, pp, qq = (arr[i]**2-arr[i+2]**2 for i in (0,1) for arr in (y,z))
        assert p+q == pp+qq and (a+s)*(p-q) == a*(pp-qq)
        assert (p-q)*gcd(a, s) % a == 0
        assert [p,q,pp,qq].count(0) in (0,1,4)
    return True


def join(n, H, T):
    p = list(yz(n))
    row = defaultdict(list)
    for a in range(1,n+1):
        for k in range(1,n+1):
            s = k-a
            if s == 0 or abs(s) >= H:
                continue
            for (i,j), (u,v) in product(p,repeat=2):
                d, w = freq(a,s,(i,u),(j,v))
                if abs(d) <= 6*n:
                    row[s,d,w].append((a,i,j,u,v))
    counts = Counter()
    for (s,delta,tau), block in row.items():
        for (a,i,j,u,v),(b,k,l,x,r) in product(block, repeat=2):
            t = b-a
            if abs(t) >= T:
                continue
            y, z = (i,u,k,x),(j,v,l,r)
            assert check_entry(a, s, t, y, z)
            if i == u or j == v or k == x or l == r:
                counts["zero difference"] += 1
            elif t == 0:
                counts["t=0"] += 1
            elif components(y)[2] == 2*s*t:
                counts["u=0"] += 1
            else:
                counts["u!=0"] += 1
    print("join unsigned coordinates", n, H, T, *sorted(counts.items()), flush=True)


def buckets(R, width):
    # Here width is a bin width, independent of the coordinate bound.
    Y = [y for y in product(range(R+1),repeat=4) if y[0]!=y[1] and y[2]!=y[3]]
    data = {y:components(y) for y in Y}
    counts = Counter()
    for s,t in product((-2,-1,1,2),(-4,-3,-2,-1,1,2,3,4)):
        table = defaultdict(list)
        for y, (d,dp,L,w) in data.items():
            u = L-2*s*t
            if not u:
                continue
            Ly = t*dp-s*w
            j = (d*u+2*s*Ly)//(u*width)
            table[L, Ly%(2*abs(u)), j].append(y)
        E = sum(len(g)**2 for g in table.values())
        cross = 0
        for (L, h, j), group in table.items():
            r = 4*s*t-L
            u = L-2*s*t
            for y in group:
                d, dp, _, w = data[y]
                Ly = t*dp-s*w
                centre = -j-2*s*s//width
                for k in range(centre-15, centre+16):
                    for z in table.get((r,h,k), ()):
                        f, fp, _, v = data[z]
                        Lz = t*fp-s*v
                        a = (Ly-Lz)//(2*u)
                        assert 2*u*a == Ly-Lz
                        x = 4*a*s+2*s*s+d+f
                        assert u*x == u*(d+f+2*s*s)+2*s*(Ly-Lz)
                        if abs(x)<=12*width:
                            assert x == 4*(a+t)*s+2*s*s+dp+fp
                            assert a*(d-f)+s*(y[0]**2-z[0]**2) == (
                                (a+t)*(dp-fp)+s*(y[2]**2-z[2]**2))
                            cross+=1
                for m in group:
                    e, ep, _, v = data[m]
                    D, W = d-e, w-v
                    assert D == dp-ep
                    assert (t*D-s*W)%(2*abs(u)) == 0
                    assert abs(L*D-2*s*s*W)<width*abs(u)
                    assert L*D-2*s*s*W == 2*s*(t*D-s*W)+D*u
                    assert 2*t*t*D-L*W == 2*t*(t*D-s*W)-W*u
                    first = L*D == 2*s*s*W
                    second = L*W == 2*t*t*D
                    if D==0:
                        counts["D=0"]+=1
                    elif first:
                        C = 2*s*s*(y[0]**2-m[0]**2)-D*d
                        assert C == (2*s*s-D)*y[2]**2+D*y[3]**2-2*s*s*m[2]**2
                        assert y[2]**2-y[3]**2-m[2]**2+m[3]**2 == D
                        counts["first special" if D==2*s*s else "first"]+=1
                    elif second:
                        counts["second"]+=1
                    else:
                        counts["regular"]+=1
        assert cross <= 31*E
        counts["all cross"]+=cross
    if width==9 and R==3:
        assert counts["second"]>0
    print("bins",R,width,*sorted(counts.items()),flush=True)


def solve(rows):
    # Identifies a rational interpolant on all rows, even for deficient rank.
    M = [list(map(Fraction,r)) for r in rows]
    piv = []
    for i in range(3):
        h = len(piv)
        k = next((k for k in range(h,len(M)) if M[k][i]), None)
        if k is None:
            continue
        M[k],M[h] = M[h],M[k]
        v = M[h][i]
        M[h] = [x/v for x in M[h]]
        for k in range(len(M)):
            if k!=h:
                M[k] = [x-M[k][i]*y for x,y in zip(M[k],M[h])]
        piv.append(i)
    assert all(not any(v) for v in M[len(piv):])
    a = [Fraction(0)]*3
    for k,p in enumerate(piv):
        a[p] = M[k][-1]
    assert all(t*a[0]+s*a[1]+h*a[2]==q for t,s,h,q in rows)
    return a, len(piv)


def approx(B, L, D, W, st):
    assert abs(L) > B**79 and 0 < abs(D) <= B**72 and abs(W) <= B**144
    n = B**72
    rows = []
    for s,t in st:
        assert 0<abs(s)<B**3 and 0<abs(t)<B**18
        u = L-2*s*t
        v = t*D-s*W
        q = Fraction(v,u)
        dy = Fraction(t*D-s*W,L)-Fraction(2*s*s*t*W,L**2)
        assert q-dy == Fraction(2*s*t*t*D,L*u)-Fraction(4*s**3*t*t*W,L**2*u)
        assert abs(q-dy)*n <= 12*B**25
        if v%(2*abs(u)) == 0 and L*D!=2*s*s*W and L*W!=2*t*t*D:
            rows.append((t,s,s*s*t,int(q)))
    if not rows:
        return (0,0,"empty")
    a, rank = solve(rows)
    Q = prod(x.denominator for x in a)
    x,y,z = (int(Q*i) for i in a)
    for t,s,h,q in rows:
        assert (Q*D-L*x)*t%s==0 and (Q*W+L*y)*s%t==0
        if Q*D==L*x and Q*W==-L*y:
            assert x!=0 and 2*x*t%s==0
        assert (L*D-2*s*s*W)%(L-2*s*t)==0
        assert (2*t*t*D-L*W)%(L-2*s*t)==0
    mode = "s" if Q*D!=L*x else ("t" if Q*W!=-L*y else "both")
    return rank, len(rows),mode


def integer_interpolation():
    # Produce three nonproportional rows using a rational expansion.
    # L is a multiple of K, and 2st follows one linear relation on those rows.
    st = [(s,t) for s in range(-5,6) if s for t in range(-8,9) if t]
    result = Counter()
    B = 32
    n = B**72
    for L in [2*n*B**7, -2*n*B**7]:
        for s,t in [(1,3),(-2,5),(4,-7)]:
            for D in (37*s, 104*s, -2123*s):
                for q in (-18,0,14):
                    W = (t*D-q*(L-2*s*t))//s
                    if W*s != t*D-q*(L-2*s*t):
                        continue
                    out = approx(B,L,D,W,st)
                    result[out]+=1
                    assert out[0]>0
    # A degree-three interpolant on a grid chosen in advance.
    for a in (1,-1,4):
        D = 4*a
        L = 2*n*B**7
        # Make three t-values on three different s using
        # tD-sW=(L-2st)*(2*C*s); hence t*(D+4*C*s*s)=s*(W+2*C*L).
        W = -2*a*L+40*a
        out=approx(B,L,D,W,st)
        assert out[0]>=2
        result[out]+=1
    # With the cubic column independent, the coefficient fit must have rank 3.
    L = 2*B**79
    h = 16*B**14
    assert L%h==0
    W = -(L//h-12)*L-44*h
    out = approx(B,L,-24,W,[(i,h) for i in range(1,7)])
    assert out == (3,3,"s"), out
    result[out]+=1
    # Case where the second divisor must be used instead of the first.
    k = 4*B**7
    out = approx(B,L,L//k,48*k-2*L,[(5,2*k),(1,4*k)])
    assert out == (2,2,"t"),out
    result[out]+=1
    print("integer interpolation",*sorted(result.items()),flush=True)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    quick=ap.parse_args().quick
    for n in ([2,3,4,5] if quick else [2,3,4,5,6,7,8,10,12]):
        blocks(n,min(4,n),min(7,n))
    for n in ([3] if quick else [3,4,5,6,8]):
        join(n,min(n,4),min(n,6))
    buckets(3 if quick else 5, 4)
    buckets(3, 9)
    integer_interpolation()
    print("PASS",flush=True)
