"""Read the marked polynomial from one modular grid insertion.

Directly insert a large outer generator. The oracle below only
uses products of gaps on the unmarked Catalan grid. In particular
it does not evaluate the high power via an exponential plus a
lower polynomial. The second implementation marks a grid slot.
"""
from math import comb
from fractions import Fraction as Q
from functools import cache
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1] / 'onebracket'))
from grid import value, ev, gap, power, mark

if not __debug__:
    raise RuntimeError("Enable assertions.")


def query(D,E,r,x,mod):
    """Z(x) modulo mod. Work in (Z/mod)[t]/t^(r+1)."""
    n=r+1
    one=(1,)+(0,)*r
    zero=(0,)*n
    @cache
    def y(j):
        return tuple((comb(2*i,i)//(i+1))*j**(i+1)%mod for i in range(n))

    def minus(a,b):
        return tuple((p-q)%mod for p,q in zip(a,b))

    def mult(a,b):
        return tuple(sum(a[t]*b[i-t] for t in range(i+1))%mod for i in range(n))

    @cache
    def gen(i,j,d):
        a,b=one,minus(y(j),y(i))
        while d>0:
            if d&1:
                a=mult(a,b)
            d//=2
            if d:
                b=mult(b,b)
        return a

    @cache
    def bracket(word,s):
        # tuple of outer-to-inner even exponents
        assert len(s)==len(word)+1
        if len(word)==1:
            return gen(*s,word[0])
        A,T=word[0],word[1:]
        p=bracket(T,s[:-1])
        q=bracket(T,s[1:])
        t=minus(mult(p,gen(*s[-2:],A)),mult(q,gen(*s[:2],A)))
        t=minus(t,mult(minus(p,q),gen(s[0],s[-1],A)))
        for j in range(len(T)):
            u=minus(gen(*s[j+1:j+3],A),gen(*s[j:j+2],A))
            t=minus(t,mult(u,bracket(T,s[:j+1]+s[j+2:])))
        return t
    res=bracket((2*x,)+(D,)*(r-1)+(E,),tuple(range(r+2)))
    assert not any(res[:-1])
    for f in (bracket,gen,y):
        f.cache_clear()
    return res[-1]


def height(D,E,r,scale=1):
    K=(r-1)*D+E
    R=r+1
    M=K+2*r-2
    H=scale*20**(r-1)*Q(16,15)**K*R**M
    ell=1
    x=R
    while x<=8*M*H:
        ell+=1
        x*=R
    assert 2*x>=ell*(r+1)
    return M,H,ell,x


def unpack(z,x,r,M):
    assert 0<=z<x**(r+1)
    digits=[]
    for _ in range(r+1):
        d=(z+x//2)%x-x//2
        assert 2*abs(d)<x
        z=(z-d)//x
        digits.append(d)
    assert z in (0,1)
    assert digits[0]%M==0
    f=-digits[0]//M
    assert all(i%2==0 for i in digits[1:])
    def J(q):
        t=Q(q-2,2)
        return r*f-sum(c*t**j for j,c in enumerate(digits[1:]))/Q(2)
    return f,J,digits


def run(r,terms,special=False):
    scale=sum(abs(c) for c,d,e in terms)
    M,H,ell,x=height(*terms[0][1:],r,scale)
    assert all(height(d,e,r,scale)[0]==M for c,d,e in terms)
    mod=x**(r+1)
    def test(t,md):
        return sum(c*query(d,e,r,t,md) for c,d,e in terms)%md
    residue=test(x,(1<<r)*mod)
    assert residue%(1<<r)==0
    f,J,p=unpack(residue>>r,x,r,M)
    assert sum(map(abs,p))<4*M*H
    if len(terms)==1:
        assert residue!=0 and (p[r] or p[r-1])
    full=[]
    for c,D,E in terms:
        F=E
        for _ in range(r-1):
            F=(D,F)
        full.append((c,F))
    L=sum(c*value(F) for c,F in full)
    assert L==f*2**(r-1)
    for q in range(-2,r+6):
        assert J(q)==sum(c*mark(F,1,q-4) for c,F in full)
    if scale==1:
        for t in (M+2, M+3, 2*M+5):
            # the height theorem makes [-md/2,md/2) an exact interval
            denom=2**r*M*(r+1)**(2*t)
            md=2*denom*(int(H)+2)
            ans=(test(t,md)+md//2)%md-md//2
            assert abs(Q(ans,denom)-f)<Q(1,2)
            assert round(Q(ans,denom))==f
            assert ans==2**r*(M*(r+1)**(2*t)*f+sum(c*t**j for j,c in enumerate(p)))
    if special:
        print('depth',r,'terms',terms,'ell',ell,'x',x,'modulus bits',mod.bit_length())
        print('L',L,'digits low first',p)
    for u in (ev,gap,power):
        u.cache_clear()
    return int(residue!=0),mod.bit_length()


if __name__=='__main__':
    out=[]
    for d,e in ((2,4),(4,2),(4,6),(4,8),(6,4),(6,12),(8,4)):
        for r in range(2,9):
            out.append(run(r,[(1,d,e)],d==2 and r in (3,7)))
    print('nonzero residues of single words',sum(v for v,t in out),'of',len(out))
    print('largest modulus in bits',max(t for v,t in out))
    print('ordinary rounding comparisons',3*len(out))
    assert run(3,[(77,2,6),(-157,4,2)],True)[0]
    print('All comparisons passed.')
