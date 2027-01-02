"""Third correction via exact ordered chamber recurrences in Decimal.
Only mpmath is required. Run with python -B chambers.py 14.
"""
from decimal import Decimal as D, getcontext
from functools import cache
from itertools import combinations_with_replacement, groupby
from math import factorial as fact, comb, prod
import sys
import mpmath as mp

getcontext().prec=66
mp.mp.dps=76
H=14
R=3
M=140
J=34
zero=D(0)
one=D(1)

@cache
def single(s):
    return D(mp.nstr(mp.zeta(s),72))

@cache
def small(word):
    """Strict finite sums restricted to n<M."""
    a=[one]+[zero]*len(word)
    for n in range(1,M):
        for j in range(len(word),0,-1):
            a[j]+=a[j-1]/n**word[-j]
    return a[-1]

@cache
def hurwitz(p,include):
    # Tail starting at n (include) or n+1, as a series in 1/n.
    ans=[(p-1,one/(p-1)),(p,D('0.5') if include else D('-0.5'))]
    for k in range(2,J+1,2):
        num,den=mp.bernfrac(k)
        ans.append((p-1+k,D(int(num)*comb(p+k-2,k-1))/(k*int(den))))
    return ans

@cache
def upper(word,include):
    if len(word)==1: return hurwitz(word[0],include)
    out={}
    for j,c in upper(word[:-1],False):
        for i,b in hurwitz(j+word[-1],include):
            if i<=J+sum(word)-len(word):
                out[i]=out.get(i,zero)+c*b
    return tuple(out.items())

@cache
def mz(word):
    """Stuffle finite part with zeta(1)=0 and larger indices first."""
    if not word:return one
    if word[0]==1:
        tail=word[1:]
        mult=1
        a=zero
        for j in range(len(tail)):
            a-=mz(tail[:j]+(1+tail[j],)+tail[j+1:])
            w=tail[:j+1]+(1,)+tail[j+1:]
            if w==word:mult+=1
            else:a-=mz(w)
        return a/mult
    if len(word)==1:return single(word[0])
    a=small(word)
    for i in range(1,len(word)+1):
        a+=small(word[i:])*sum(x/M**j for j,x in upper(word[:i],True))
    return a

@cache
def star(word):
    out=zero
    for mask in range(1<<max(0,len(word)-1)):
        w=[]
        for i,x in enumerate(word):
            if i and (mask>>(i-1))&1:w[-1]+=x
            else:w.append(x)
        out+=mz(tuple(w))
    return out

class P(dict):
    """Truncated Laurent series in (1/N,z)."""
    def __add__(a,b):
        out=P(a)
        if not isinstance(b,P):b=P({(0,0):D(b)})
        for k,x in b.items():out[k]=out.get(k,zero)+x
        return out
    __radd__=__add__
    def __neg__(a):return P((k,-v) for k,v in a.items())
    def __sub__(a,b):return a+-b
    def __rsub__(a,b):return -a+b
    def __mul__(a,b):
        if not isinstance(b,P):
            return P((k,v*b) for k,v in a.items() if v and b)
        out=P()
        for (i,j),x in a.items():
            if not x:continue
            for (r,s),y in b.items():
                if i+r<=R and j+s<=H+5 and y:
                    k=(i+r,j+s)
                    out[k]=out.get(k,zero)+x*y
        return out
    __rmul__=__mul__
    def __truediv__(a,s):return a*(one/s)
    def __pow__(a,n):
        if not n:return unit
        if n==1:return a
        if n==2:return a*a
        if n%2:return a*(a**(n-1))
        return (a**(n//2))**2

unit=P({(0,0):one})
z=P({(0,1):one})
t=P({(1,0):one})

def reverse(a):
    c=a[0,0]
    v=1-a/c
    out=unit
    v.pop((0,0),None)
    for _ in range(R if all(i>0 for i,j in v) else H+5):out=1+v*out
    return out/c

def prefix(k,i):
    u=i*(i-k)
    return P({(0,1):D(i),(1,2):D(u),(2,3):D((2*i-k)*u),
              (3,4):D((2*i-k)**2*u+u*u)})

@cache
def transform(k):
    pi=D(mp.nstr(mp.pi,72))
    a=P({(0,2*j):(-1)**j*(pi*k)**(2*j)/fact(2*j+1) for j in range((H+5)//2+1)})
    return reverse(a)

def scaled_inverse(s):
    return P({(0,-1):one})*reverse(P({(i,j-1):x for (i,j),x in s.items()}))


def nested(ss,weak):
    """Ordered positive indices. The weak sum may end with zero indices."""
    powers=[[(-s)**i for i in range(H+6)] for s in ss]
    def rec(word):
        if len(word)==len(ss):return unit*(star(word) if weak else mz(word))
        a=P()
        for j in range(H+6-sum(word)+len(word)):
            a+=powers[len(word)][j]*rec(word+(j+1,))
        return a
    ans=rec(())
    if weak and ss:ans+=nested(ss[:-1],True)*scaled_inverse(ss[-1])
    return ans

def integrals(weights):
    k=len(weights)
    total=sum(weights)
    a=[prefix(total,sum(weights[:j])) for j in range(k+1)]
    d=[a[j+1]-a[j] for j in range(k)]
    @cache
    def block(i,j):return a[j]-a[i]
    @cache
    def basic(cuts):
        total=P()
        for l in range(len(cuts)-1):
            left=tuple(-block(0,j) for j in cuts[l:0:-1])
            right=tuple(block(j,k) for j in cuts[l+1:-1])
            total+=(-1)**l*nested(left,False)*nested(right,True)
        return total*transform(sum(weights))*P({(0,-1):one/sum(weights)})
    @cache
    def integral(items):
        # Items: (left cut, right cut, denominator exponent, integer shift)
        for i,(l,r,p,b) in enumerate(items):
            if p>1:
                w=items[:i]+((l,r,p-1,b-1),)+items[i+1:]
                return ((block(l,r)+b-1)*integral(w)-contacts(w,i))/(p-1)
        for i,(l,r,p,b) in enumerate(items):
            if b:
                s=b-1 if b>0 else b
                w=items[:i]+((l,r,0,s),)+items[i+1:]
                inv=reverse(block(l,r)+s) if s else scaled_inverse(block(l,r))
                shifted=items[:i]+((l,r,1,b-1 if b>0 else b+1),)+items[i+1:]
                return contacts(w,i)*inv-integral(shifted)
        return basic(tuple(x[0] for x in items)+(k,))
    def merge(w,i):
        l,m,p,b=w[i];j,r,q,c=w[i+1]
        assert j==m
        return integral(w[:i]+((l,r,p+q,b+c),)+w[i+2:])
    def contacts(w,i):
        return (merge(w,i-1) if i else P())-(merge(w,i) if i<len(w)-1 else P())
    def moment(shift):
        x=integral(tuple((i,i+1,2,1+v) for i,v in enumerate(shift)))
        assert max([abs(q) for (a,b),q in x.items() if b<0]+[0])<D('1e-38')
        return P((a,b) for a,b in x.items() if a[1]>=0)
    return d,moment

def ordered(weights,order=3):
    k=len(weights)
    d,moment=integrals(weights)
    groups={}
    for j in range(order+1):
        pref=(-t)**j*prod(reverse(1+i*t) for i in range(1,j+1))
        for edges in combinations_with_replacement(range(k*k),j):
            q=pref/prod(fact(len(list(g))) for _,g in groupby(edges))
            a=[0]*k; b=[0]*k; shift=[0]*k
            for edge in edges:
                i,l=divmod(edge,k)
                q=q*(d[i]+a[i])*(d[l]-b[l])
                a[i]+=1; b[l]+=1
                if i>l:shift[i]+=1; shift[l]-=1
            key=tuple(shift)
            groups[key]=groups.get(key,P())+q
    x=sum(q*moment(s) for s,q in groups.items())*fact(k)*(1-(sum(weights)*z*t)**2)
    return x

def equal(k):
    x=ordered((1,)*k)
    assert max([abs(x.get((0,j),0)-(transform(1)**k).get((0,j),0)) for j in range(H+1)])<D('1e-35')
    return x

def universal():
    m=equal(1)
    inv=reverse(m)
    a=equal(2)*inv**2-1
    b=equal(3)*inv**3-1-3*a
    c=equal(4)*inv**4-1-6*a-4*b-3*a**2
    for i,p in enumerate([a,b,c],1):
        assert max([abs(x) for (l,h),x in p.items() if l<i and h<=H]+[0])<D('1e-35')
    # Linear coefficient in the number of equal marks, normalized by m.
    corr=-a/2+b/3-c/4-3*a**2/4+2*a*b-5*a**3/2
    logm=sum((-1)**(i-1)*(m-1)**i/i for i in range(1,H//2+1))
    result=logm+corr
    assert abs(result[3,2]-single(2)+D(5)/3)<D("1e-35")
    assert max(abs(result.get((3,j),zero)) for j in range(1,H+1,2))<D('1e-32')
    return result

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    H=int(sys.argv[1]) if len(sys.argv)>1 else 14
    if H<2 or H>30 or H%2:raise ValueError('use even H between 2 and 30')
    result=universal()
    print("h u beta theta phi")
    for h in range(2,H+1,2):
        print(h,*[f'{result[r,h]:.30f}' for r in range(4)])
    print("Z(5,3,3)",f'{mz((5,3,3)):.35f}')

