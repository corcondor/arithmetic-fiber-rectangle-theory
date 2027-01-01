"""Syndromes and carries for the iterated bracket. Python 3.10+.
The ordinary-series recurrence and laurent.py are adapted from the earlier Dual_digits note.
"""
from functools import reduce
from operator import xor
from itertools import combinations
from collections import Counter
from fractions import Fraction
from laurent import expand


def val(n):
    assert n
    return (n&-n).bit_length()-1


def dual(N):
    w=[0]*(N+3)
    j=w.copy()
    w[1]=1
    for n in range(1,N+1):
        if n>1:
            w[n]=sum(w[k]*(1-2*(n-k))*j[n-k] for k in range(1,n))
        j[n]=sum(k*w[k]*w[n+1-k] for k in range(1,n+1))
    def T(v):
        return [sum(k*w[n+1-k]*v[k] for k in range(1,n+1)) for n in range(N+1)]
    f=T(T(j))
    w2=[sum(w[i]*w[n-i] for i in range(1,n)) for n in range(N+3)]
    g=[sum(w[i]*w2[n-i] for i in range(1,n)) for n in range(N+3)]
    assert w[:5]==[0,1,-1,10,-229] and f[:5]==[0,1,-15,450,-21575]
    for m in range(1,N+1):
        b=[Fraction(0)]*m+[Fraction(1)]
        for k in range(m-1,0,-1):
            b[k]=Fraction(2*k*k,m-k)*sum((r+1)*g[r+2-k]*b[r] for r in range(k+1,m+1))
        c=sum(f[k]*b[k] for k in range(1,m+1))
        assert all(x.denominator%2 for x in b) and c.denominator%2
        assert val(w[m])==val(f[m])==m.bit_count()-1
        yield m,b,[b[k]*f[k] for k in range(m+1)]

def residue(q,bits):
    mod=1<<bits
    return q.numerator*pow(q.denominator,-1,mod)%mod


def labels(length,weight):
    for I in combinations(range(length),weight):
        yield sum(1<<i for i in I)


def syndrome(row,ell,j):
    return {t:sum(1 for k in row if k&t==t)%2
            for s in range(1,min(j,ell)+1) for t in labels(ell,s)}


def decode(m,j,signals):
    d=m&-m
    row={t|d for t,q in signals.items() if q and t.bit_count()==j and t%(2*d)==0}
    for s in range(j,0,-1):
        for t in labels(m.bit_length(),s):
            if (signals[t]+sum(1 for k in row if k&t==t))%2:
                row.add(t)
    return row


def centers(m,lam,j):
    d=m&-m
    u=m-d
    v=u-lam
    q=(u&v)&-(u&v)
    assert q
    p=(u|v)&(q-1)
    answer=[0,1,d,d+q]
    for _ in range(j):
        if p:
            bit=1<<(p.bit_length()-1)
            answer.append(d+bit)
            p-=bit
    return list(dict.fromkeys(answer))


def direct(N=89,precision=9):
    for m,b,A in dual(N):
        ell=m.bit_length()
        K=2*m*m*(m+1)
        lam=K*expand(max(1,ell-val(K)),m)[0].get(0,0)
        assert all(residue(b[k],1)==int(((m-k)&(m-k-lam))==0) for k in range(1,m+1))
        c=sum(A)
        values=[residue(x,precision) for x in A]
        r=0
        for j in range(precision):
            row={k for k,u in enumerate(values) if u>>j&1}
            if j:
                signals=syndrome(row,ell,j)
                assert decode(m,j,signals)==row
                if j==m.bit_count()-1:
                    assert signals[m-(m&-m)]==1
                if not residue(c,1):
                    cs=centers(m,lam,j)
                    assert len(cs)<=j+4
                    assert all(min((k^s).bit_count() for s in cs)<j for k in row)
                    if j==1 and not residue(c,2):
                        assert len(row) in (0,2)
                    if j==2:
                        groups=[set() for _ in cs]
                        for k in row:
                            h=next(i for i,s in enumerate(cs) if (k^s).bit_count()<=1)
                            groups[h].add(k^cs[h])
                        decoded=set()
                        for s,B in zip(cs,groups):
                            number=reduce(xor,B,0)
                            decoded.update(s^i for i in labels(ell,1) if number&i)
                            if (len(B)+number.bit_count())%2:
                                decoded.add(s)
                        assert row==decoded
            else:
                assert row<={m&-m}
            assert (len(row)+r)%2==residue(c,precision)>>j&1
            r=(len(row)+r)//2
        if m==89:
            assert {k for k,u in enumerate(values) if u&4}=={17,25,65,73}
        if m==9:
            assert c==Fraction(-2476641627000,7)
            print('m=9, c =',c,'terms mod 16 =',[x%16 for x in values[1:]])
    print('Exact dual rows, monomial decoder, Hamming balls, carries PASS')


def constants():
    for m in range(1,32,4):
        H=expand(5,m)[0]
        assert H.get(0,0)==20
        for j in range(-16,17):
            if j:
                assert H.get(j,0)%(2<<val(j))=={-2:1,-4:6,-8:8}.get(j,0)
    R0,R256=(expand(16,m)[0].get(0,0) for m in (0,256))
    assert (R0,R256)==(33940,50324)
    print('R(0), R(256) mod 65536 =',R0,R256)
    return R0//4


def code(r,t,D):
    N=(1<<r)-1
    a=N+t
    assert 4<=t<a and a>=10
    low=[u for u in range(1,1<<t,2) if (D*u*u-5)%(2<<t)==1<<t]
    assert len(low)==2 and sum(low)==1<<t
    words=[i for i in range(1<<N) if reduce(xor,(k+1 for k in range(N) if i>>k&1),0)==0]
    depths=[(20<<(2*a))+((u+(h<<t))<<a) for u in low for h in words]
    assert len(set(depths))==1<<(N-r+1)
    assert min((i^j).bit_count() for i,j in combinations(depths,2))==3
    spectrum=Counter()
    for m in depths:
        J=(m>>a)-(20<<a)
        assert val(D*J*J-5)==t
        vc=J.bit_count()+t
        assert vc==m.bit_count()-1+(t-1)
        assert 3*(m-1)-(m-1).bit_count()+vc==3*(m-1)-a-1+t
        spectrum[vc]+=1
    print('a, t, low words, number of depths, predicted exponent distribution:')
    print(a,t,low,len(depths),sorted(spectrum.items()))
    assert spectrum=={6:1,7:1,9:7,10:14,11:7,13:1,14:1}


def distribution(D):
    for a in range(10,14):
        histogram=Counter(min(a,val(D*j*j-5)) for j in range(1,1<<a,2))
        expected={t:1<<(a-t+1) for t in range(3,a)}
        expected[a]=4
        assert histogram==expected
    print('Low-word counts PASS')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled.')
    D=constants()
    direct()
    distribution(D)
    code(3,4,D)
