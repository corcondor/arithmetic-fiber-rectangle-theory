"""Cut enumeration, full integer Smith forms and the collapsed polynomial."""
from functools import cache
from itertools import permutations
from math import comb,gcd
from flint import fmpz_poly as P
from sympy.matrices.normalforms import smith_normal_form
from sympy import Matrix, ZZ
from chord import compositions

if not __debug__:
    raise RuntimeError("Please enable assertions.")


def powers(a,p):
    u=0
    while a%p==0:
        a//=p
        u+=1
    return p**u


def content(d,e):
    q=abs(e-d)
    g=1
    for p in range(2,q+1):
        if q%p:
            continue
        q//=powers(q,p)
        u=powers(d,p)
        if all(powers(s+u,p)==s+u for s in (d,e)):
            g*=p
    return g


def H(d,e):
    t=P([0,1])
    return ((1-t)**d*(t**e-1)-(1-t)**e*(t**d-1)+t**d-t**e)


@cache
def cut(x,y):
    return (-1)**y*comb(x,y)


@cache
def direct(v,k):
    # Direct odd one-letter cuts on arbitrary (also even-index) words.
    if not k:
        return int(not v)
    h=k[0]
    z = direct(v[:-1],k[1:]) if v[-1]==h else 0
    for j,(a,b) in enumerate(zip(v,v[1:])):
        if a+b<h:
            continue
        c=cut(h,a)-cut(h,b)
        if c:
            z+=c*direct(v[:j]+(a+b-h,)+v[j+2:],k[1:])
    return z


def smith(A,n,g):
    s = smith_normal_form(Matrix(A),domain=ZZ).diagonal()
    assert list(map(abs,s))==[1]+[g]*n


def test(d,e,r):
    n=r-1
    w=d*n+e+r
    g=content(d,e)
    labels=[(d,)*j+(e,)+(d,)*(n-j) for j in range(r)]
    coeff=[[0]*r for _ in range(w-r+1)]
    rows=[]
    for a in compositions(w,r):
        v=tuple(t-1 for t in a)
        q=[direct(v,k) for k in labels]
        if a[0]>1 and any(q):
            rows.append(q)
        for j in range(r):
            coeff[v[-1]][j]+=q[j]
        assert all((x-q[0])%g==0 for x in q)
    smith(coeff,n,g)
    # A full uncollapsed check using only convergent words, for small examples.
    if len(rows)<2200:
        smith(rows,n,g)
    polys=list(map(lambda a:P(list(a)),zip(*coeff)))
    t=P([0,1])
    R=H(d,e)
    assert all(x(1)==1 for x in polys)
    for j in range(n):
        assert polys[j+1]-polys[j]==(1-t)**(j*d)*R
    a=sum((-1)**(n-j)*comb(n,j)*z for j,z in enumerate(polys))
    assert a==R*((1-t)**d-1)**(n-1)
    assert abs(int(a.content()))==g
    direct.cache_clear()
    return len(rows)<2200


def collapsing(d,e,r):
    # Independently build all reduced columns by appending letters.
    n=r-1
    t=P([0,1])
    q=[]
    for j in range(r):
        letters=(d,)*j+(e,)+(d,)*(n-j)
        y=t**letters[-1]
        for h in reversed(letters[:-1]):
            y=(1-t)**h*(y-1)+t**h
        q.append(y)
    z=H(d,e)
    assert z.content()==content(d,e)
    for j in range(n):
        assert q[j+1]-q[j]==(1-t)**(d*j)*z


if __name__=='__main__':
    total=0
    for d in range(2,102,2):
        for e in range(d+2,106,2):
            assert content(d,e)==abs(int(H(d,e).content()))
            total+=1
    print('binary forms checked',total)
    tests={2:20,3:14,4:10,5:8,6:6}
    all_forms=small=0
    for r,h in tests.items():
        for d,e in permutations(range(2,h+1,2),2):
            if comb(d*(r-1)+e+r-1,r-1)>65000:
                continue
            small+=test(d,e,r)
            all_forms+=1
        print('through r',r,'collapsed Smith',all_forms,'full convergent Smith',small,flush=True)
    for a,b in ((3,5),(3,7),(3,9),(5,3),(5,7),(5,25),(7,15),(7,25),(9,3),
                (11,121),(13,169),(41,1681),(1681,41)):
        d,e=a-1,b-1
        for r in [2,3,5] if a>100 or b>100 else [2,3,8,16]:
            collapsing(d,e,r)
        print((a,b),'g',content(d,e),flush=True)
