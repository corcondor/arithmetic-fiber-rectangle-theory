"""Exact real-time Taylor coefficients from powers of the spin Hamiltonian.

Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
All computations use the standard library. No Pauli commutator code is used.
"""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Leave assertions enabled")


def drift(h,l,g,b):
    """Extract the coefficient from the exponential moment in the paper."""
    assert 1 <= l < h
    a = [F(1)]
    for m in range(1,l+1):
        a.append(g*sum((j*a[m-j]/factorial(j+1)
                        for j in range(2,m+1,2)),F(0))/m)
    return b*sum((a[j]*factorial(l)/factorial(l-j))/((h+j)*(h+j+1))
                 for j in range(0,l+1,2))


def predicted(h,k,g,b):
    l = h-k
    r = h+l+1
    return (-1)**(h//2+(l+1)//2)*2**(h+r)*drift(h,l,g,b)


def generate(sig):
    # In the active pattern, bits 0..3 index the four active spins. The state vector uses 512 consecutive
    # entries per active pattern, so indexing the bath is especially cheap.
    cols = [i for i in range(16) if (-1)**i.bit_count()==sig]+[15]
    out = []
    for a in range(16):
        m = 4-2*a.bit_count()
        q = [4-2*(a^i).bit_count() for i in cols]
        for w in range(512):
            z = 9-2*w.bit_count()
            out.append((m*m-4-z*z+9)//2-sum(
                x*(-1)**(w>>i&1) for i,x in enumerate(q)))
    return out


def powers(diag,g):
    v = [1]*8192
    seq = [v]
    for _ in range(8):
        nxt = [x*y for x,y in zip(v,diag)]
        for j in range(13):
            bit = 1<<j
            nxt = [x-g*v[i^bit] for i,x in enumerate(nxt)]
        v = nxt
        seq.append(v)
    return [[u[i:i+512] for i in range(0,8192,512)] for u in seq]


def derivative(P,Q,r):
    # Reduced coefficient before multiplication by i^r / (8192 r!).
    # The simultaneous action of S4 on pairs of bit strings preserves the table
    # up to a permutation of bath sites. Use the counts of the four column types.
    seen = {}
    d = []
    for x in range(16):
        row = []
        for y in range(16):
            key = x.bit_count(), y.bit_count(), (x&y).bit_count()
            if key not in seen:
                z = 0
                for j in range(r+1):
                    a = sum(u*v for u,v in zip(P[j][x],P[r-j][y]))
                    b = sum(u*v for u,v in zip(Q[j][x],Q[r-j][y]))
                    z += (-1)**j*comb(r,j)*(a-b)
                seen[key] = z
            row.append(seen[key])
        d.append(row)
    assert all(d[x][y]==(-1)**r*d[y][x] for x in range(16) for y in range(16))
    return d


def measure(d,r,word):
    flip = sum(1<<i for i,a in enumerate(word) if a in "XY")
    parity = sum(1<<i for i,a in enumerate(word) if a in "YZ")
    val = sum(d[x][x^flip]*(-1)**((x&parity).bit_count()) for x in range(16))
    if not val:
        return F(0)
    phase = r+word.count("Y")
    assert phase%2==0
    return F((-1)**(phase//2)*val,8192*factorial(r))


def check_13():
    A,B = generate(1),generate(-1)
    for g in range(9):
        P,Q = powers(A,g),powers(B,g)
        hits = {}
        for r in range(9):
            d = derivative(P,Q,r)
            if r<4:
                assert not any(map(any,d))
                continue
            for ops in product("IXYZ",repeat=4):
                k = 4-ops.count("I")
                first = 4 if k==4 else 9-k
                if k==0 or r>first:
                    continue
                value = measure(d,r,ops)
                if r<first:
                    assert value==0
                elif value:
                    key = "".join(sorted(a for a in ops if a!="I"))
                    assert hits.setdefault(key,value)==value
        expected = {"YYYY":F(-512),"XYY":F(-12032,15)*g}
        for k,op in enumerate(("X","YZ","XZZ"),1):
            expected[op] = predicted(4,k,g,g)
        assert hits=={k:v for k,v in expected.items() if v},(hits,expected)
        if g in (0,1,2):
            print("g",g,*(s+"="+str(hits[s]) for s in sorted(hits)))
    print("All Pauli supports on 13 spins, g=0 through 8. Polynomial interpolation OK.")


def one_column(h,m,g,b):
    # Root sign +. Of the h-1 other signs, m are negative. Reduce the state by
    # permutations inside the positive and negative groups, keeping both counts.
    n = h-1-m
    labels = list(product((1,-1),range(n+1),range(m+1),(1,-1)))
    index = {a:i for i,a in enumerate(labels)}
    H,meta = [],[]
    for t,i,j,w in labels:
        u,v = n-2*i,m-2*j
        row = [(((t+u+v)**2-h)//2-w*(t+u-v),index[t,i,j,w]),
               (-g,index[-t,i,j,w]),(-b,index[t,i,j,-w])]
        for c,p,q in ((i,i-1,j),(n-i,i+1,j),(j,i,j-1),(m-j,i,j+1)):
            if c:
                row.append((-g*c,index[t,p,q,w]))
        H.append(row)
        meta.append((t,i+j,index[-t,i,j,w],comb(n,i)*comb(m,j)))
    V = [[1]*len(labels)]
    for _ in range(2*h):
        z = V[-1]
        V.append([sum(c*z[x] for c,x in row) for row in H])
    return V,meta


@lru_cache(None)
def elementary(n,k,i):
    # Sum of all k-fold products of signs with i minuses.
    return sum((-1)**r*comb(i,r)*comb(n-i,k-r) for r in range(k+1))


def check_projection(h,g,b):
    # Directly sum the top Fourier projection for a single column. Both signs
    # of its first entry give the same answer by flipping its bath spin.
    values = [[0]*h for _ in range(2*h+1)]
    for m in range(h):
        V,meta = one_column(h,m,g,b)
        mult = 2*comb(h-1,m)*(-1)**m
        for r in range(h,2*h+1):
            arr = [0]*h
            ys = r%2
            pref = [(-1)**j*comb(r,j) for j in range(r+1)]
            for x,(t,i,y,count) in enumerate(meta):
                val = sum(c*V[j][x]*V[r-j][y] for j,c in enumerate(pref))
                arr[i] += val*count*(t if ys else 1)
            for k in range(1,h):
                if k%2==ys or r>2*h-k+1:
                    continue
                values[r][k] += mult*sum(w*elementary(h-1,k-1,i)
                                           for i,w in enumerate(arr))
    for k in range(1,h):
        end = 2*h-k+1
        assert all(values[r][k]==0 for r in range(h,end))
        v = F((-1)**((end+end%2)//2)*values[end][k],
              factorial(end)*2**(h+1)*comb(h-1,k-1))
        assert v==predicted(h,k,g,b),(h,k,g,b,v,predicted(h,k,g,b))
    return h-1


def check_more():
    for h in range(4,17,2):
        count = sum(check_projection(h,g,b) for g,b in ((0,1),(1,1),(2,3)))
        print("Top column projection, h",h,"checks",count,"OK")


if __name__=="__main__":
    check_13()
    check_more()
