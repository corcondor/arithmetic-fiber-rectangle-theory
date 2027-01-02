"""First ground-energy difference at 20, despite equal counts through 20.
Python 3.10+. Enumerate affine subspaces and also check by projection.
"""
from itertools import combinations
from operator import xor
from functools import reduce
from fractions import Fraction as Q
from readout import walsh
from weights import flats
from twenty import affine

P = [0,8,2,12,4,5,6,1,7,9,3,10,11,13,14,15]
R = [0,11,7,1,4,8,6,5,3,9,10,14,12,2,13,15]
P2 = [0,1,2,3,4,6,5,7,8,9,10,11,12,13,14,15]
R2 = [0,1,5,3,4,9,7,13,6,12,10,11,8,14,2,15]


def lifted(p,h):
    assert p[0]==0 and sorted(p)==list(range(16)) and h%2==0
    a = sum(1<<i for i in range(256) if ((i>>4&p[i%16]).bit_count()^(h>>(i%16)))&1)
    assert set(walsh(256,a))=={-16,16}
    return a


def project(p,h):
    planes = {frozenset((0,x,y,x^y)) for x,y in combinations(range(1,16),2)}
    spaces = [frozenset((0,)+t) for t in flats(4)]
    def translates(L):
        return {frozenset(x^s for x in v) for v in L for s in range(16)}
    aplanes = translates(planes)
    aspaces = translates(spaces)
    ok = {z for z in aplanes if reduce(xor,(p[x] for x in z))==0}
    a = len(planes & ok)
    b = len(ok)
    l = [U for U in spaces if all(t in ok for t in aplanes if 0 not in t and t<=U)]
    r = [U for U in aspaces if all(t in ok for t in aplanes if t<=U)]
    def sign(U):
        return (-1)**sum(h>>x & 1 for x in U)
    A = 106 + 42*a + 168*sum(map(sign,l))
    B = 16*106 + 168*b + 1344*sum(map(sign,r))
    nu,z = divmod(16**6-16**3*A,336)
    v,w = divmod(16**8-16**4*B,2688)
    assert z==w==0
    print("projection",a,b,len(l),len(r),"odd subspaces",nu,v)
    return nu,v


def linear(m,f,g):
    a = b = 0
    for W in flats(m):
        t = sum(1<<i for i in W)
        a += (t & f).bit_count()%2
        b += (t & g).bit_count()%2
    return a,b


def compare(label,q,u,v):
    print(label,"q",q,"linear",u,"affine",v)
    X = v[0]-v[1]
    Y = q*(u[0]-u[1])
    db = 7967232*q**4*(2*X-Y)
    de = q**4*X*Q(-3383775939079421120977,2476694568960)
    assert db==0 and de!=0
    print("delta b20",db,"delta e20",de)


def main():
    for p,h,r in ((P,0,R),(P2,0xa664,R2)):
        f = lifted(p,h)
        g = lifted(r,0)
        print("tables",hex(f),hex(g))
        z = project(p,h)
        w = project(r,0)
        u = linear(8,f,g)
        v = affine(8,f,g)
        assert z==(u[0],v[0]) and w==(u[1],v[1])
        compare("two 512-vertex completions",256,u,v)
    # With identity projection each point of a linear/affine 3-flat lifts
    # as the graph of a linear/affine map into six bits.
    h = 0x121c4a20f288e000
    k = 0x8106040898c06880
    u,v = linear(6,h,k),affine(6,h,k)
    assert u==(683,675) and v==(5651,5395)
    compare("identity projection",4096,tuple(a<<18 for a in u),tuple(a<<24 for a in v))
    f,g = 0xb84850002888a000,0xf40450002888a000
    u,v = linear(6,f,g),affine(6,f,g)
    assert u==(680,680) and v==(5552,5488)
    print("same linear counts, different affine counts on 64 labels",u,v)


if __name__=="__main__":
    main()
