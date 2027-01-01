"""Finite Laurent certificates for the two residue classes (Python 3.10+).

Requires the accompanying laurent.py. Run with assertions enabled.
The integer m is replaced by a formal variable, not sampled at large depths.
"""
from math import factorial
from laurent import Poly, expand

BITS = 28
MOD = 1 << BITS
PIVOTS_5 = [0]*6 + [3,3,6,6,9,9,11,11,14,14,16,17,17,19]
PIVOTS_6 = [0]*7 + [3,3,6,6,9,9,11,11,14,14,16,16,17,17,20,20,22,22,24,27]


def valuation(z):
    return (z & -z).bit_length()-1 if z else BITS


def residue_jet(n, t):
    """Return R(t+X) in (Z/2^BITS)[X]/X^n. Laurent coefficients use y=1-z."""
    h0,z,w,_,dx = expand(BITS,t)
    y = Poly({1:1})
    K = z*w*w*w*Poly({-2:1})
    M = -(1-2*z)*w*w*w*Poly({-2:1})
    def D(p):
        return y*z*dx(p)

    def mul(u,v):
        return [sum((u[j]*v[i-j] for j in range(i+1)),Poly(0)) for i in range(n)]

    def coeff(u,p,i):
        return sum((a*u[i-j] for j,a in enumerate(p) if i>=j and a),Poly(0))

    # In ascending powers of X, m = t+X:
    A = [3*t*t+2*t,6*t+2,3]          # 3m^2+2m
    C = [3*t+1,3]                     # 3m+1
    F = [2*t*t*(t+1),2*A[0],2*C[0],2] # 2m^2(m+1)

    def step(g):
        u = [K*v for v in g]
        uu = mul(u,u)
        b = [D(u[i])+coeff(uu,F,i) for i in range(n)]
        ub = mul(u,b)
        return [Poly(int(i==0))-2*(coeff(u,A,i)-coeff(b,C,i)+D(b[i])+coeff(ub,F,i))
                for i in range(n)]

    g = [Poly(1)]+[Poly(0)]*(n-1)
    for _ in range(BITS):
        g = step(g)
    assert step(g)==g
    R = [(M*v).get(0,0) for v in g]
    assert R[0]==h0.get(0,0)
    return R, F


def coefficient_table(R,F,degree):
    labels = [(i,j) for j in range(degree+1) for i in range(degree+1-j)
              if (i,j)!=(0,6)]
    n = len(labels)
    assert len(R)>=n+1
    H = [sum(a*R[i-j] for j,a in enumerate(F) if j<=i)%MOD for i in range(n+1)]
    powers = [[1]+[0]*n]
    for j in range(1,degree+1):
        powers.append([sum(H[k]*powers[-1][i-k] for k in range(i+1))%MOD
                       for i in range(n+1)])
    return labels, [[0]*i+powers[j][:n+1-i] for i,j in labels]


def pivots(rows):
    """Unimodular row operations. The final (tail) column is never a pivot."""
    exponents = []
    order = []
    tail = []
    columns = list(range(len(rows)))
    while rows:
        d,i,j = min((valuation(value),i,j)
                    for i,r in enumerate(rows) for j,value in enumerate(r[:-1]))
        assert d<BITS
        row = rows.pop(i)
        order.append(columns.pop(j))
        exponents.append(d)
        tail.append(valuation(row[-1]))
        inv = pow(row[j]>>d,-1,MOD)
        for k,r in enumerate(rows):
            factor = (r[j]>>d)*inv % MOD
            assert (r[j]-factor*row[j])%MOD==0
            rows[k] = [(r[l]-factor*row[l])%MOD for l in range(len(r)) if l!=j]
    return exponents,order,tail


def main():
    for t in (0,-1):
        R,F = residue_jet(28,t)
        print("center",t,"R modulo",MOD,":",R)
        for degree in (5,6):
            labels,rows = coefficient_table(R,F,degree)
            v,order,tail = pivots(rows)
            cost = sum(i+j for i,j in labels)
            n = len(labels)
            assert sum(j for i,j in labels)<=cost//2
            assert (n,cost,n*(n-1)//2)==((21,70,210) if degree==5 else (27,106,351))
            assert v==(PIVOTS_5+[20-t] if degree==5 else PIVOTS_6)
            assert sum(v)==(175-t if degree==5 else 287)
            assert min(x-y for x,y in zip(tail,v))>=-1
            assert max(v)<=27<2*15
            assert factorial(n)*(1<<(3*cost//2))<1<<sum(v)
            print("degree",degree,"n",n,"total degree sum",cost)
            print("pivot columns",order)
            print("pivot valuations",v,"sum",sum(v))
            print("tail valuations capped at",BITS,tail)
    assert 10*(15-2)+2**14>10*(26*4*15+27)
    print("PASS")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    main()
