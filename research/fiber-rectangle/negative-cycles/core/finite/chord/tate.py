"""Exact Tate remainders on the ordinary chord -1 -> i.

Uses the Galois denominator lemma in tate.md, not integer-relation fitting.
Numbers and rounding are by python-flint ball arithmetic.
"""
from math import lcm,factorial
from fractions import Fraction as Q
from functools import cache
from flint import acb,arb,ctx
import twocuts as alg

if not __debug__:
    raise RuntimeError('Please enable assertions.')

ctx.prec=360
J,H=402,700
tau=acb(0,2*arb.pi())


def cyclic_bound(w):
    # Betti action over Q(i).
    D=4**w * (factorial(w)&-factorial(w))
    for p in range(3,w+2,2):
        if any(p%j==0 for j in range(3,p,2)):continue
        r=w//(p-1)
        D*=p**r
        while r:
            r//=p
            D*=p**r
    return D


def chord_pair(s,t):
    return (0,)*(s-1)+(1,)+(0,)*(t-1)+(1,)


def all_chords(W):
    terms={chord_pair(s,n-s) for n in range(2,W+1) for s in range(1,n)}
    U=sorted({u[j:] for u in terms for j in range(len(u)+1)},key=lambda u:(len(u),u))
    F=dict.fromkeys(U,acb(0))
    F[()]=acb(1)
    h=acb(1,1)/8
    for i in range(8):
        x=-1+i*h
        theta=[h/(x-j) for j in (0,1)]
        assert all(abs(u)<=arb(1)/4 for u in theta)
        a=F.copy()
        for k in range(J):
            b={():acb(0)}
            for u in U[1:]:
                z=theta[u[0]]*(a[u[1:]]-k*a[u])/(k+1)
                b[u]=z
                F[u]+=z
            a=b
        tail=arb(0,arb(3)**(i+1)/arb(2)**J)
        for u in U[1:]:
            F[u]+=acb(tail,tail)
    return {(0,s,n-s):(F[chord_pair(s,n-s)]/tau**n).real
            for n in range(2,W+1) for s in range(1,n)}


@cache
def harmonic(s):
    # H_j(s), j=0,...,H-1.
    if not s:return (arb(1),)*H
    t=harmonic(s[1:])
    z=[arb(0)]
    for j in range(1,H):
        z.append(z[-1]+t[j-1]/j**s[0])
    return tuple(z)


@cache
def half(u):
    if not u:return arb(1)
    s=[]
    k=1
    for letter in u:
        if letter:
            s.append(k)
            k=1
        else:k+=1
    assert k==1
    t=harmonic(tuple(s[1:]))
    z=sum(t[j-1]/(j**s[0] * 2**j) for j in range(1,H+1))
    return z+arb(0,arb(3)**len(s)*(arb(2)/3)**(H+1))


def ordinary(s,t):
    u=chord_pair(s,t)
    return sum(half(tuple(1-a for a in reversed(u[:j])))*half(u[j:])
               for j in range(len(u)+1))


def scaled(c,x):
    return c.numerator*x/c.denominator


def recover(w,s,mat,chords):
    f=alg.solve(alg.zeta(w,s),mat)
    assert set(f.keys())<=set(chords.keys())
    rem=ordinary(s,w-s)/(tau**w).real-sum(scaled(c,chords[k]) for k,c in f.items())
    den=2*lcm(*(c.denominator for c in f.values()))*cyclic_bound(w)
    iv=rem*den
    num=iv.unique_fmpz()
    assert num is not None and iv.rad()<arb(1)/8
    return f,Q(int(num),den),den


def main(W=12):
    ch=all_chords(W)
    N=0
    ds=alg.d.build(8)
    for w in range(4,W+1,2):
        mat=alg.echelon(w)
        print("w",w,"Galois bound",cyclic_bound(w))
        for s in range(2,w):
            f,x,den=recover(w,s,mat,ch)
            if w<=6:
                z=ds.full(alg.d.Z(s,w-s,0,0))
                assert alg.d.axpy(z,f,-1)=={():x}
            if (w,s)==(8,5):
                assert den==8486706061846668902400 and den*x==-42956534054117376
                print("certified integer",den*x)
                print("zeta(5,3)",ordinary(5,3).str(42))
                print("doubled input lcm times bound",den)
                print("Tate",x)
                for k,c in sorted(f.items()):print(k[1:],c)
            print((s,w-s),len(f),x)
            N+=1
    print('double shuffle independently agrees at weights 4,6')
    print("certified double zetas",N)

if __name__=='__main__':main()
