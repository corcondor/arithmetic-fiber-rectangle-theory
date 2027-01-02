"""Certify all positive 11-adic layers of m+1. No search over m.
Standard library only. Run in the repository with the existing certificates.
"""
from fractions import Fraction
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
base = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(base / "eleventh"))
from all11 import TABLES
from eleven import Poly, load, p
assert p == 11

V_TABLE = ("0800000000003 7846665094308 875174A75940A "
           "9946444221804 0000000000001")


def polynomial(table):
    return Poly({(i,j):int(c,11) for i,row in enumerate(table.split())
                 for j,c in enumerate(row)})


def divisible(A,P):
    # Exact long division over F_11. No series truncation.
    f = A.t.copy()
    u,v = max(P.t)
    inv = pow(P.t[u,v],-1,p)
    for i in range(max(i for i,j in f), -1, -1):
        top = max((b for a,b in f if a==i),default=-1)
        for j in range(top,-1,-1):
            c = f.get((i,j),0)*inv % p
            if not c:
                continue
            assert i>=u and j>=v
            for (a,b),d in P.t.items():
                edge = i-u+a,j-v+b
                f[edge] = (f.get(edge,0)-c*d)%p
    assert not any(f.values())


def velocity():
    data = load()
    X = Poly({(1,0):1})
    R = [data["R"+str(i)] for i in range(p)]
    N = R[0]*R[1]+X*sum((j*(R[j]*R[12-j]) for j in range(2,11)),Poly({}))
    Q = data["Q"]*data["Q"]
    A = polynomial(V_TABLE)
    assert A.t[0,1] and (0,0) not in A.t
    # Horner scheme for Q^12 A(X,N/Q)
    F = Poly({})
    power = Poly({(0,0):1})
    for j in range(12,-1,-1):
        col = Poly({(i,0):c for (i,k),c in A.t.items() if k==j})
        F = F*N + col*power
        if j:
            power = power*Q
    divisible(F,data["P"])
    print("V at multiples of 11: exact polynomial identity OK")


def diagonal(A,D,n=32):
    c = {}
    for i in range(n+1):
        for j in range(n+1):
            val = A.t.get((i,j),0)
            for (k,l),b in D.t.items():
                if k+l and k<=i and l<=j:
                    val -= b*c[i-k,j-l]
            c[i,j] = val*pow(D.t[0,0],-1,p)%p
    return [c[i,i] for i in range(n+1)]


def orbit(table,period):
    P = polynomial(table)
    D = Poly({(i,i+j-1):v for (i,j),v in P.t.items()})
    A = Poly({(i,i+j):j*v for (i,j),v in P.t.items()})
    E = D
    for _ in range(p-2):
        E = E*D
    states = [None]
    for h in range(1,period+3):
        if h==2:
            second = A.t
        if h==period+2:
            assert A.t == second
            break
        states.append(diagonal(A,D))
        A = (A*E).cartier()
    print("Cartier state 2 repeats after",period,"steps")
    return lambda h: states[1 if h==1 else 2+(h-2)%period]


def red(q):
    a = Fraction(q)
    return a.numerator*pow(a.denominator,-1,11)%11


def entries(f,u,d):
    # Coefficients through d+22 of the chosen Artin-Hasse lift.
    g = [1]
    for i in range(1,d+23):
        g.append(sum(2*d*u[j if j%11 else j//11]*g[i-j]
                     for j in range(1,i+1))/Fraction(i))
    assert all(Fraction(a).denominator%11 for a in g)
    t = [red(sum(f[j]*g[i-j] for j in range(1,i+1))) for i in range(d+23)]
    b = [red(sum(2*u[j]*t[i-j]/Fraction(j) for j in range(1,i) if j%11))
         for i in range(d+12)]
    c = red(sum(u[j]*b[d-j]/Fraction(j) for j in range(1,d)))
    return t[d],t[d+11],t[d+22],b[d],b[d+11],c


def row(h,V,U):
    v,u,w = V(h),U(h),U(h+1)
    f = [(a-6*b)%11 for a,b in zip(u,v)]
    digits,slopes = "",""
    cap = 0
    for d in range(1,11):
        t,t1,t2,b,b1,c = entries(f,u,d)
        digits += "0123456789A"[t]
        if (w[1]-u[1])%11==0:
            assert h==16 and t
            slope = (4*w[1]+2*(w[3]-u[3])*pow(3*(w[2]-u[2]),-1,11))%11
            assert slope==10
            cap += 1
        elif not t:
            inv = pow(2*d*(w[1]-u[1]),-1,11)
            slope = (b+t1*inv)%11
            if slope:
                slopes += f" {d}:L{slope}"
                cap += 1
            else:
                s,s2 = 2*w[1],2*d*(w[2]-u[2])
                quad = (c+b1*inv+(t2-s*t1)*inv**2-s2*t1*inv**3)%11
                assert quad
                slopes += f" {d}:Q{quad}"
                cap += 2
    if h==16:
        slopes = " second step, odd branch slope 10 times the leading digit"
    return digits,cap,slopes


if __name__=="__main__":
    velocity()
    V = orbit(V_TABLE,10)
    U = orbit(TABLES[-1],20)
    rows = [row(h,V,U) for h in range(1,22)]
    assert rows[0] == rows[20]
    for h,(digits,cap,slopes) in enumerate(rows[:20],1):
        print(f"{h:2}  {digits}  {cap:2}{slopes}")
    assert sum(r[1] for r in rows[:20])==33
    print("cap per 20 successive valuations = 33")
    U0 = orbit(TABLES[0],10)
    assert [(U0(11)[j]-U0(10)[j])%11 for j in (1,2,3)] == [0,10,5]
    print("m divisible by 11, layer multiple of 10: discrepancies 0 10 5")
    # Direct value at h=1,d=2,q=0 from the original recurrence.
    from lift import ordinary
    from math import factorial
    # Need two extra 11 factors to normalize. Use the corresponding modulus.
    a,k = ordinary(21,11**4)
    for j in range(1,21):
        a = [((n-j)*a[n-1]+2*(n+1)*sum(i*i*a[i-1]*k[n-i-1]
             for i in range(1,n)))%11**4 for n in range(1,22)]
    assert a[-1]%121==0 and a[-1]//121*pow(factorial(20)*22//121,-1,121)%121==11
    print("T_21 = 11 mod 121")
