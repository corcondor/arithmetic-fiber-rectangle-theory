"""Ordinary ordered slots, logarithms and their chord coordinates."""
from fractions import Fraction as F
from functools import cache
from math import gcd, lcm, comb
from chord import Chord, word, compositions, clear, residue


if not __debug__:
    raise RuntimeError("Please enable assertions.")

paths = Chord(2,0,end=0)
paths.start = None


@cache
def normalized(s):
    k = paths.row(word(s,(0,)*len(s)))
    return {tuple(i for i,c in u):v / normal(tuple(i for i,c in u)) for u,v in k.items()}


@cache
def normal(s):
    z = F(1)
    for i in s:
        assert i>=3 and i%2
        z *= F(2**(2*i-1),1-2**(i-1))
    return z


def at(a,b,n,j):
    return (a,)*j + (b,) + (a,)*(n-j)


def vector(s,a=3,b=5):
    t = normalized(s)
    assert all(k.count(a)==len(s)-1 and k.count(b)==1 for k in t)
    return [t.get(at(a,b,len(s)-1,j), F(0)) for j in range(len(s))]


def step(x):
    return [b-a for a,b in zip(x,x[1:])]


def combine(x,a,y):
    return [b+a*c for b,c in zip(x,y)]


def slots(r):
    n = r-1
    Z = [vector(at(3,5,n,j)) for j in range(n+1)]
    for j,row in enumerate(Z):
        assert row == ([-5*int(J==j) for J in range(r)] if j<n else [6]*n+[1])
    U = [0]*r
    for j in range(n):
        k = n-1-j
        P = vector((3,)*j+(2,6)+(3,)*k)
        Y = combine(P,3**(j+1)-1,Z[j+1])
        assert Y==[18*3**j-10*3**i if i<=j else 0 for i in range(r)]
        t = (2,-1,-2,1)[j%4]
        assert t*3**(j+1)%5==1
        H = [t*p for p in Y]
        for i in range(j+1):
            u = (t*Y[i]-1)/5
            assert u.denominator==1
            H = combine(H,u,Z[i])
        assert combine(H,-1,U) == [int(i==j) for i in range(r)]
        U=H
    assert combine(Z[n],-6,U)==[0]*n+[1]
    return n+1


def bernoulli(n):
    b = [F(1)]
    for k in range(1,n+1):
        if k%2 and k>1:
            b.append(F(0))
        else:
            b.append(-sum(comb(k+1,i)*b[i] for i in range(k))/(k+1))
    return b


def oracle(a,b,n):
    # Direct logarithm over all cuts into consecutive blocks.
    # State (number of repeated letters, list of entries for the one-B word).
    z = [F(0)]*(n+1)
    for m in range(1,n+2):
        for parts in compositions(n+1,m):
            t = parts[-1]-1
            v = vector(at(a,b,t,t),a,b)
            for p in parts[:-1]:
                x = normalized((a,)*p)
                assert x=={(a,)*p:F(1)}
                # Inserting p A's into a one-B word.
                v = [sum(c*comb(J,j)*comb(t+p-J,t-j) for j,c in enumerate(v))
                     for J in range(t+p+1)]
                t += p
            z = combine(z,F((-1)**(m-1),m),v)
    return z


def expected(t, n, plus):
    if plus:
        return [6*(-1)**n*t[n]-5*sum(comb(i,j)*t[n-j] for j in range(i+1))
                for i in range(n+1)]
    return [sum(comb(i,j)*(-5)**j*t[n-j] for j in range(i+1))
            for i in range(n+1)]


def log_checks(N=256):
    t = bernoulli(N-1)
    for n in range(1,N):
        r=n+1
        for plus in (True,False):
            u = [(6*(-1)**n-5)*t[n] if plus else t[n]]
            u.extend((-5 if plus else (-5)**j)*t[n-j] for j in range(1,n+1))
            if n<=48:
                z = expected(t,n,plus)
                if n<=9:
                    assert z==oracle(*((3,5) if plus else (5,3)),n)
                v=z
                for q in u:
                    assert q==v[0]
                    v=step(v)
            D=lcm(*(q.denominator for q in u))
            prim=1
            for p in range(2,n+2):
                if all(p%j for j in range(2,p)) and (p!=5 or not n%4):
                    prim*=p
            assert D==prim
            c=gcd(*(int(x*D) for x in u))
            e = int(n==3) if plus else (int(n%5==0) if n%4==2 else
                        1+int((n-1)%5==0) if n%4==3 else 0)
            assert c==5**e
        if r<=12:
            print('r',r,'denominator',D,'gcd +,-',5 if r==4 else 1,c)
    print('direct logarithm through r=10, forward differences through r=49,')
    print('Bernoulli denominator and content through r=%d'%N)


def good(a,b):
    c = 0
    for v,u in zip(a,b):
        c+=v-u
        if c<0 or c&u:
            return False
    return c==0


def support(r):
    w=3*r+2
    plus = set()
    minus = set()
    for t in compositions(w,r):
        u=tuple(v-1 for v in t)
        if good(u,(2,)*(r-1)+(4,)):
            plus.add(t)
        if good(u,(4,)+(2,)*(r-1)):
            minus.add(t)
    assert len(plus)==(r+1)*2**(r-2)
    assert len(minus)==(3 if r==2 else 7*2**(r-3))
    assert len(plus&minus)==int(r==2)
    if r<=5:
        # Independently take the actual chord cuts of the sum.
        C=Chord(2,0)
        for u,t in [(plus,(3,)*(r-1)+(5,)), (minus,(5,)+(3,)*(r-1))]:
            z=set()
            for s in u:
                z.symmetric_difference_update(tuple(k for k,c in key)
                      for key,x in C.row(word(s,(0,)*r)).items() if residue(x,2))
            assert z=={t}
    print('r',r,'occupied +,-',len(plus),len(minus),'common',len(plus&minus),flush=True)


if __name__ == '__main__':
    log_checks()
    for r in range(2,19):
        slots(r)
    print('explicit integral inverse via original cuts through r=18',flush=True)
    clear()
    for r in range(2,8):
        support(r)
        clear()
