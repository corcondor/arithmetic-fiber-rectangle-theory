"""Check the two branches and the independent finite-field witnesses."""
from verify import seeds,base_L,multipliers
from laurent import expand
from math import prod
from fractions import Fraction

if not __debug__:
    raise SystemExit('Enable assertions')


def reference(b):
    """Return r_1 and r_3 by lifting one constant square root."""
    D=1<<b
    c=expand(b+5,0)[0][0]//4
    g=1
    for i in range(2,b+2):
        if (c*g*g-5)%(1<<(i+2)):
            g+=1<<i
    assert (c*g*g-5)%(8*D)==0 and g%4==1
    return ((g-D//2)%(4*D),(-g-D//2)%(4*D))


def u(b,r):
    m=(20<< (2*b))+(r<<b)
    R=expand(b+5,m)[0][0]
    return ((m>>b)**2*(m+1)*(R//4))%(8<<b)


def test():
    P=[5,7,11,13,17,19,23,29,31]
    K,F=seeds(127)
    L=base_L(K,F)
    mu={p:multipliers(p,K) for p in P+[127]}
    bad={p:[0]+[r for r in range(1,p) if not (mu[p][r]*L[r])%p]
         for p in mu}
    assert Fraction(prod(len(bad[p]) for p in P),prod(P))==Fraction(7776,4775249765)
    assert bad[127]==[0,126]
    assert prod(L[1:126])%127==99 and prod(mu[127][1:126])%127==116
    assert L[5]%5==2 and L[3]%5==3
    print('b r m first-prime residue')
    for b in range(3,11):
        D=1<<b
        if b<5:
            rows=tuple(sorted((r for r in range(1,4*D,2) if u(b,r)==5),key=lambda r:r%4))
            assert rows==((21,3) if b==3 else (9,39))
        else:
            rows=reference(b)
            assert sum(rows) in (3*D,7*D)
            assert all(u(b,r)==5 for r in rows)
        for r in rows:
            m=20*D*D+r*D
            p=next(q for q in P+[127] if m%q not in bad[q])
            a,j=divmod(m,p)
            y=L[j]*pow(4*mu[p][j],a,p)%p
            assert y
            print(b,r,m,p,y)
    print('127 sums')
    for a in (43,47):
        out=[a*pow(4,i,127)%127 for i in range(7)]
        assert not set(out)&{0,125,126}
        print(a,out)


if __name__=='__main__':
    test()
