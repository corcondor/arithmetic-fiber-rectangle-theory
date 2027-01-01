"""Integer recovery and a sharp Chebyshev threshold, using exact fractions."""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods'))
from check import algebra, recurrence

if not __debug__:
    raise RuntimeError("Please keep assertions enabled")


def cat(n):
    return comb(2*n,n)//(n+1)


def law(f):
    """Compute M(x^n) using d=1-f(t)/f(2t) and (J-1728)/64."""
    n = len(f)
    d = [0]*n
    for i in range(1,n):
        d[i] = (2**i-1)*f[i]-sum(d[j]*2**(i-j)*f[i-j] for j in range(1,i))

    def sq(x,n):
        return [sum(x[t]*x[k-t] for t in range(max(k-len(x)+1,0),min(len(x),k+1)))
                for k in range(n)]
    w = sq(d,n)
    F = [0]*n
    for k in range(1,n):
        F[k] = 9*d[k]+sum(w[i]*(F[k-i]-d[k-i]) for i in range(1,k+1))
    u = sq(F,n+1)
    return [Q(u[i+2]-4*u[i+1],81) for i in range(n-1)]


def cheb(mu):
    a,b = [2],[-4,1]
    out = [mu[0]]
    polys = [[Q(1)]]
    for n in range(1,len(mu)):
        polys.append([Q(x,2**(n+1)) for x in b])
        out.append(sum(x*y for x,y in zip(mu,polys[-1])))
        a,b = b,[x-4*y-4*z for x,y,z in zip([0]+b,b+[0],a+[0,0])]
    return out,polys


def exclusion():
    p = [3,1,-5,-3,3,3,-1,-3]
    expected = """1/2 25/72 23/72 -193/1296 -85/432 -1387/10368
    -487/3456 -3559/20736 -1075/6912 -9715/82944 -2791/27648
    -16229/165888 -4529/55296 -157907/2654208"""
    g = [1,-1]
    for n in range(1,15):
        step = Q(1,2**n)-2
        u = cheb(law(g+[0]))[0][-1]
        a = -u/step
        assert Q(65,64) < abs(step)
        possibles = [k for k in range(a//1-1,a//1+3)
                     if abs(cheb(law(g+[k]))[0][-1]) <= Q(65,64)]
        assert possibles == ([-1,0] if n == 1 else [-cat(n)])
        g.append(possibles[0])
        assert cheb(law(g))[0][-1] == u+step*g[-1]
    mu = law(g)
    c,polys = cheb(mu)
    assert c[1:] == list(map(Q,expected.split()))
    P = [sum(p[i]*polys[i][j] for i in range(j,len(p))) for j in range(len(p))]
    x = sum(v*w*mu[i+j] for i,v in enumerate(P) for j,w in enumerate(P))
    y = sum(v*w*(c[i+j]+c[abs(i-j)])/2 for i,v in enumerate(p) for j,w in enumerate(p))
    assert x == y == Q(-268955,5308416)
    assert law([1,-1,0,0]) == [1,0,Q(-20,9)]
    assert cheb(law([1,-1,0,0]))[0][2] == Q(13,18)
    print("Opposite orientation, bounds and both square tests PASS",x)


def positive(N):
    f = [cat(i) for i in range(N+2)]
    c = cheb(law(f))[0]
    b = [Q(1)]
    v = Q(-1,8)
    for n in range(1,N//2+1):
        vn = v*(Q(1,2)-n-1)/(n+2)
        b.append(Q(8,81)*(4*v-vn))
        assert c[2*n] == (b[n]-(b[n-2] if n>=2 else 0))/2
        v = vn
    assert all(x == 0 for x in c[1::2])
    gap = Q(31,16)+c[4]
    assert Q(7,5)<gap<Q(3,2)
    assert min(2-Q(1,2**i)-abs(c[i]) for i in range(1,N+1)) == gap
    h = f[:6]
    h[-1] += 1
    assert cheb(law(h))[0][-1] == gap
    for n in range(5,40):
        delta = 2-Q(1,2**n)
        raw = cheb(law(h+[0]))[0][-1]
        h.append(round(-raw/delta))
        assert abs(cheb(law(h))[0][-1]) < 1
    print("Positive orientation, formal Fourier transform to",N,"sharp gap",gap)
    return c


# Two altered inputs for the literal Ihara insertion of ../rectangleperiods/check.py.
def altered(m,f):
    x,lin,mul,_=algebra(m)
    Y=[[c*i**(j+1) for j,c in enumerate(f)] for i in range(m+1)]
    assert len(f)==m+1
    def dep(t): return 1 if type(t)==int else dep(t[0])+dep(t[1])
    @cache
    def ev(t,p):
        if type(t)==int:
            gap=lin((1,Y[p[1]]),(-1,Y[p[0]]))
            r=[1]+[0]*m
            for _ in range(t-1): r=mul(r,gap)
            return r
        f,g=t
        r,s=dep(f),dep(g)
        def ins(u,v,h,k):
            terms=[]
            for j in range(k):
                z=lin((1,ev(u,p[j:j+h+1])),(-1,ev(u,p[j+1:j+h+2])))
                terms.append((1,mul(z,ev(v,p[:j+1]+p[j+h+1:]))))
            return lin(*terms)
        return lin((1,ins(f,g,r,s)),(-1,ins(g,f,s,r)),
                   (1,mul(ev(g,p[:s+1]),ev(f,p[s:]))),
                   (-1,mul(ev(f,p[:r+1]),ev(g,p[r:]))))
    tree=5
    for _ in range(m-1): tree=(3,tree)
    z=ev(tree,tuple(range(m+1)))
    assert not any(z[:m-1])
    return z[m-1]

def bound(m):
    return Q(6*(3*m-4)*factorial(m-1)**2*factorial(m+1),m*(1-Q(4,2**m)))


def direct(m):
    n = m-3
    targets = []
    for j in (0,-1):
        f = [cat(i) for i in range(n+1)]+[j,0,7]
        u = altered(m,f)
        c = cheb(law(f))[0][n]
        targets.append(c+u/bound(m))
    assert targets[0]==targets[1] and abs(targets[0])>1
    print("Direct m",m,"zero target c*",targets[0])
    return targets[0]


def test(c,N):
    exact = {i:direct(i) for i in range(5,11)}
    values = recurrence(3,5,N)
    ratios = []
    for m in range(5,N+1):
        L = values[m-1]
        H = bound(m)
        cutoff = Q(36*factorial(m)**3,m-2)
        assert 2*H < cutoff <= abs(L)
        t = c[m-3]+L/H
        assert abs(t)>1
        if m in exact:
            assert exact[m]==t
        ratios.append((abs(t),m))
    print("Outside the interval for every m=5..%d. Smallest |c*|, depth:"%N,*min(ratios))
    print("PASS")


if __name__=='__main__':
    exclusion()
    test(positive(160),160)
