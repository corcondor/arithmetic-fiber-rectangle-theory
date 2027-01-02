"""All input to the period evaluation comes from one fixed closed path.
The separate finite ordered product at the end is a check only.
"""
from functools import cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"crossings"))
from loops import ZERO, ONE, UNIT, Disk, contour, up


def splits(w):
    for k in range(1,len(w)+1):
        for cuts in combinations(range(1,len(w)), k-1):
            c = (0,)+cuts+(len(w),)
            yield [w[i:j] for i,j in zip(c,c[1:])]


def binary(idx):
    return ''.join('0'*(j-1)+'1' for j in idx)


def swap(w):
    return w.translate(str.maketrans('01','10'))


def table(indices):
    need = {'','0'}

    @cache
    def plan(w):
        if not w.strip('0'):
            return
        v = w+'0'
        if w[0]=='0':
            plan(v[1:])
        for i in range(2,len(v)+1):
            plan(v[i:])
            for j in range(i):
                need.add(v[j:i])

    for v in map(binary,indices):
        for i in range(len(v)):
            plan(v[i:])
            for j in range(i+1,len(v)+1):
                plan(swap(v[i:j]))
    print("One square around zero, Taylor coefficients including empty word",
          len(need),"max length",max(map(len,need)))
    M = contour('0',need)
    # Integral of dz/z on this path is purely imaginary. Invert its disk
    # on the imaginary axis. No numerical value of pi or log 2 is supplied.
    a = M['0']
    assert a.r >= abs(a.x) and a.y > a.r
    low = UNIT**2//(a.y+a.r)
    inv = Disk(0,-low,up(UNIT**2,a.y-a.r)-low)

    @cache
    def pw(w,k):
        if k==1:
            return M[w]
        return sum((M[w[:i]]*pw(w[i:],k-1)
                    for i in range(1,len(w)-k+2)),ZERO)

    @cache
    def logword(w):
        return inv*sum((pw(w,j).div(j).scale((-1)**(j+1))
                        for j in range(1,len(w)+1)),ZERO)

    @cache
    def g(w):
        if not w:
            return ONE
        if not w.strip('0'):
            return ZERO
        v = w+'0'
        return (g(v[1:]) if w[0]=='0' else ZERO) + sum(
            (logword(v[:i])*g(v[i:]) for i in range(2,len(v)+1)),ZERO)

    @cache
    def phi(w):
        return g(w)-sum((g(swap(w[:i]))*phi(w[i:])
                         for i in range(1,len(w)+1)),ZERO)
    return {i:phi(binary(i)).scale((-1)**len(i)) for i in indices}


def ordered(targets):
    indices = {(5,3),(2,),(3,),(2,1),(8,2,1,1),(5,3,3)}
    for v in targets:
        for spl in splits(v):
            for w in spl:
                for groups in splits(w):
                    indices.add(tuple(map(sum,groups)))
    z = table(indices)
    assert z[3,].contains(z[2,1])

    @cache
    def word(w):
        return sum((z[tuple(map(sum,groups))].div(prod(factorial(len(t)) for t in groups))
                    for groups in splits(w)),ZERO)
    return z,{v:sum((prod((word(w) for w in spl),start=ONE)
                    .scale((-1)**(len(spl)+1)).div(len(spl)) for spl in splits(v)),ZERO)
              for v in targets}


def direct(a,b,m,N):
    # Multiply the N exponentials in decreasing order. Keep X^j and
    # X^j Y for j=0,...,m-1. All coefficients are interval disks.
    p = [ONE]+[ZERO]*(m-1)
    y = [ZERO]*m
    for j in range(N,0,-1):
        xx = [j**(a*i)*factorial(i) for i in range(m)]
        yy = [v*(i+1)*j**b for i,v in enumerate(xx)]
        y = [y[k]+sum((p[k-i].div(yy[i]) for i in range(k+1)),ZERO)
             for k in range(m)]
        p = [sum((p[k-i].div(xx[i]) for i in range(k+1)),ZERO)
             for k in range(m)]
    C = ZERO
    for spl in splits('X'*(m-1)+'Y'):
        w=prod((p[len(t)] for t in spl[:-1]),start=y[len(spl[-1])-1])
        C=C+w.scale((-1)**(len(spl)+1)).div(len(spl))
    return Disk(C.x,C.y,C.r+up(UNIT*m*2**(2*m-2),2*N**2))


def digits(t,n):
    assert abs(t.y)<=t.r and abs(t.x)>t.r
    lo=(abs(t.x)-t.r)*10**n//UNIT
    assert lo==(abs(t.x)+t.r)*10**n//UNIT
    return ('-' if t.x<0 else '')+str(lo//10**n)+'.'+str(lo%10**n).zfill(n)


if __name__=='__main__':
    sel = [(3,5),(3,3,5),(3,3,3,5),(3,3,3,3,5),(5,5,3),(3,3,7)]
    z,t=ordered(sel)
    for key in ((5,3),(5,3,3),(8,2,1,1)):
        print('zeta'+str(key),digits(z[key],28))
    for u in sel:
        m,a,b=len(u),u[0],u[-1]
        d=direct(a,b,m,4096)
        assert d.contains(t[u])
        assert t[u].x*((-1)**((m+1)//2))*(a-b)>0
        print(f'C({a},{b}) depth {m}',digits(t[u],24))
    print("Truncated ordered products with tail bound and predicted signs PASS")
