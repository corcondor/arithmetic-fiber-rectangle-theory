"""Exact marked and equal-weight reconstruction for spinbasis.md.
Run in this directory with Python 3.10+ and assertions enabled.
"""
import sys
from pathlib import Path
from math import comb, factorial
from ordered import cross, nonsingular

if not __debug__:
    raise RuntimeError("Enable assertions.")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'rectangleperiods' / 'marked'))
from audit import symbol, normal, grid, recurrence, mod2


def data(m,n,extra=0):
    k = m//2
    S = 4*(k & -k)
    P = S*(n-1)+2
    I = [P+4*i for i in range(n)]
    r = m-1
    d = ((r*I[-1]+r-2)//(r-1))
    d += (2-d) % 4
    extraI = [d+4*i for i in range(extra)]
    L = I + extraI
    step = 1 << max(2,m.bit_length()-1)
    D = 1+m*L[-1]
    D += (-D-2*r) % step
    pos = [k+(m%2)+S*i for i in range(1,n)]
    return D, I, pos, extraI


def det(a):
    a = [list(row) for row in a]
    prev = 1
    for k in range(len(a)-1):
        pivot = a[k][k]
        assert pivot
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j], remainder = divmod(pivot*a[i][j]-a[i][k]*a[k][j],prev)
                assert remainder == 0
        prev = pivot
    return a[-1][-1]


def exact(m,n,extra):
    D, I, pos, other = data(m,n,extra)
    h = D+2*m
    R = 2**(2*m-1)*(h-2)*factorial(m)
    M = []
    shift = m-1-((m & -m).bit_length()-1)
    for p in I+other:
        a, b = p+1, D-(m-1)*p+1
        fun = symbol(a,b)
        coeffs = normal(a,b,m,fun)
        assert sum((v%2)<<i for i,v in enumerate(coeffs)) == mod2(a,b,m)
        if m <= 4:
            for t in (1,2):
                c = (t,)+(1,)*m
                assert grid(a,b,c) == fun(c)
        L = recurrence(a,b,m)
        x = sum(coeffs)
        assert x*4**(m-1) == (-1)**(m+1)*L
        assert (x & -x) == 1 << shift
        assert x*R == fun((1,)*(m+1))
        assert sum((j+2)*c for j,c in enumerate(coeffs))*(m+1) == h*x
        M.append([x]+[coeffs[j-2] for j in pos]+[cross(m,p,d,D) for d in other])
    # Permuting rows may be needed for the additional ordered block.
    s=det([z[:n] for z in M[:n]])
    assert (s & -s) == 1 << shift
    assert nonsingular([[z[0]>>shift]+z[1:] for z in M],2)
    print("m",m,"h",h,"p",I,"marks",pos,"ordered",other,"v2(det)",shift)
    if m==3 and n==2:
        print("Normalized spin and negative ordered columns:",M)


def matrices():
    count=0
    for m in range(3,101):
        for n in (2,3,5,9,17):
            D,I,pos,other=data(m,n,n)
            k=m//2
            W=k+m%2
            mask=(1 << (pos[-1]+1))-1
            # Independent truncated binary series using the product formula.
            def times(a,b):
                c=0
                while b:
                    j=b & -b
                    c^=a << (j.bit_length()-1)
                    b-=j
                return c & mask
            def power(a,n):
                v=1
                while n:
                    if n&1:
                        v=times(v,a)
                    n//=2
                    a=times(a,a)
                return v
            def column(p):
                e=D-(m-1)*p
                A=power(3,p)
                E=times((1<<p)^2,A^3)^6
                if m&1:
                    return times(times(power(E,k),2),mask ^ ((mask<<e)&mask))
                B=power(3,e)
                J=times((1<<p)^2,B)^(1<<(e+1))^(1<<p)
                return times(power(E,k-1),J)
            Y=[column(p) for p in I]
            assert nonsingular([[1]+[(u>>j)&1 for j in pos] for u in Y],2)
            assert all((m-1)*(d-p)>=d for d in other for p in I)
            assert all((D-(m-1)*p)%4==0 and p%4==2 for p in I+other)
            assert D>m*other[-1] and pos[-1]-W<I[0]
            count+=1
    print("Truncated binary spin matrices and extra column conditions:",count,"PASS")


if __name__=='__main__':
    for case in ((3,2,0),(3,2,1),(3,3,0),(4,2,0),(5,2,0),(6,2,0)):
        exact(*case)
    matrices()
