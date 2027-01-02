"""Optional check of magnification at t=1+7z. Python 3.10+, no packages.
Instead of G_m, evaluate the companion K_m via
  K_{m+1}=D_A K_m-[partial^2 K_m,U]+[partial K_m,partial U]
at arithmetic nodes. This check does not prove the infinite recurrence.
"""
from functools import cache
from math import comb, factorial
from multiprocessing import Pool
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def companion(N, t):
    """Exact integer values of V_m(t), 1<=m<=N, t positive."""
    @cache
    def edge(i, j, r, s):
        d, e = i+r*(t-1), j+s*(t-1)
        # U, K_1, and the last two summands in the K_{m+1} recursion
        a = d*d*(d*(4*j-4)-e*(4*i-2))
        b = d**3*(d*(4*j-4)-e*(4*i-1))-d*d*e*(d*(4*j-3)-e*(4*i-2))
        c = -d**2*(d*(4*j-4)-e*(4*i-1))+d*e*(d*(4*j-3)-e*(4*i-2))
        return a, b, c

    @cache
    def F(m, ell, r):
        # D_A^ell K_m with 0 or 1 marked inputs. K_0 stands for U.
        if m == ell == 0:
            return 1
        n = ell if m else ell-1
        h = min(m,2)
        lhs = max(0,m-1)
        val = F(m-1,ell+1,r) if m >= 2 else 0
        for q in range(n+1):
            i, j = q+max(1,m), n-q+1
            w = edge(i,j,0,r)[h]*F(lhs,q,0)*F(0,n-q,r)
            if r:
                w += edge(i,j,1,0)[h]*F(lhs,q,1)*F(0,n-q,0)
            val += comb(n,q)*w
        return val

    vals = [None]
    for m in range(1,N+1):
        k = F(m,0,1)*(-1)**m
        den = 2**(m+1)*m*t
        a, b = divmod(k,den)
        assert not b
        vals.append(a)
    edge.cache_clear()
    F.cache_clear()
    return vals


def coeff(vals):
    """Newton interpolation on the nodes 0,1,..."""
    out = [0]*len(vals)
    base = [1]
    while vals:
        j = len(base)-1
        r, s = divmod(vals[0],factorial(j))
        assert not s
        for i,b in enumerate(base):
            out[i] += b*r
        vals = [b-a for a,b in zip(vals,vals[1:])]
        base = [u-j*v for u,v in zip([0]+base,base+[0])]
    return out


def main():
    N = 147
    jobs = [(N,1+7*z) for z in range((N-1)//7+2)]
    if len(sys.argv) == 1:
        data = [companion(*arg) for arg in jobs]
    else:
        with Pool(int(sys.argv[1])) as pool:
            data = pool.starmap(companion,jobs)
    B = {}
    for m in range(2,N+1):
        if m%7 not in (6,0,1):
            continue
        q = (m-1)//7
        a = coeff([(1+7*z)*row[m]-data[0][m]
                   for z,row in enumerate(data[:q+2])])
        # All omitted terms reduce to zero modulo 7^(q+2).
        h = 7**(q+1)
        assert all(v%h==0 for v in a)
        B[m] = [(v//h)%7 for v in a]
    count = 0
    for m,u in B.items():
        if m+49>N:
            continue
        if m%49 == 13:
            a,b,c = 3,4,1
        elif m%49 == 29:
            a,b,c = 1,5,1
        elif m%7 == 0:
            a,b,c = 0,4,3
        elif m%49 == 48:
            a,b,c = 0,4,1
        else:
            continue
        result = [0]*(len(u)+7)
        for i,v in enumerate(u):
            result[i] += a*v
            result[i+1] += b*v
            result[i+7] += c*v
        assert B[m+49] == [v%7 for v in result], m
        count += 1
    for m in (7,13,29,48,49,56,62,78,97,98,111,127,146,147):
        print(m,''.join(map(str,B[m])))
    print("companion comparisons",count,"PASS")


if __name__ == "__main__":
    main()
