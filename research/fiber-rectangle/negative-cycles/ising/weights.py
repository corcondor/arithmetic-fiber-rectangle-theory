"""Weighted triples. Exact tests for the cancellations at 257 vertices and up.
The examples are stored directly. No randomized search is needed to replay them.
"""
from itertools import combinations
from readout import make, triangles, walsh

PAIRS = (
    (0x14126eba27d15d79c59fbf37f65c8cf4, 0xbd7d4e717712e27872aa423f934b0684,
     5632,43008,5888,39424,1),
    (0xc4c4f19740b975eacfb2fae14bcf7e9c, 0xbd7d4e717712e27872aa423f934b0684,
     5760,43008,5888,39424,2),
    (0xb53d5126022f16c4177e9fcaf56c4e14, 0x355671b8421206fce67320d325b08a86,
     5856,40448,5792,44032,4),
    (0x885621f01195b73cc56a00397872b22e, 0x270abdc596eecfe279df075ea2c7dc46,
     5920,39936,5888,43520,8),
)


def flats(m):
    """Each three-dimensional subspace has one reduced row echelon basis."""
    for piv in combinations(range(m),3):
        cells = [(i,j) for i,p in enumerate(piv) for j in range(p+1,m) if j not in piv]
        for bits in range(1<<len(cells)):
            r = [1<<p for p in piv]
            for k,(i,j) in enumerate(cells):
                r[i] |= ((bits>>k)&1)<<j
            x,y,z = r
            yield x,y,z,x^y,y^z,z^x,x^y^z


def data(m,mask):
    q = 1<<m
    assert not mask&1 and mask < 1<<q
    F = [(-1)**(mask>>i&1) for i in range(q)]
    D = [F[a]*sum(F[b]*F[b^a] for b in range(q)) for a in range(q)]
    nu = T = count = 0
    for U in flats(m):
        count += 1
        if sum(F[u] for u in U)%4==1:
            nu += 1
            T += sum(D[u] for u in U)
    assert count == (q-1)*(q-2)*(q-4)//168
    # Independent verification by 3 labelled vectors without a rank test.
    A = B = 0
    for a in range(q):
        h = [F[b]*F[b^a] for b in range(q)]
        p = F[a]*sum(h[x]*h[y]*h[x^y] for x in range(q) for y in range(q))
        A += p
        B += p*D[a]
    assert A == q**3-336*nu and B == q*q*sum(D)-48*T
    return nu,T,A,B


def records(mask):
    """Forget all labels after directly counting through graph edges."""
    return triangles(make(128,mask))


def compare(f,g,nu,T,nu2,T2,c):
    print("inputs",hex(f),hex(g))
    assert records(f)==records(g)
    a,t,A,B = data(7,f)
    b,s,U,V = data(7,g)
    assert (a,t,b,s)==(nu,T,nu2,T2)
    assert B-V == -48*(t-s)
    assert 2*c*(A-U)+B-V == 0 and A!=U
    print("equal star records on K257, (nu,T)",(a,t),(b,s))
    print("extra columns",c,"vertices",256+c)
    delta = []
    for j in range(c-1,c+2):
        L = 14*j*(a-b)+t-s
        delta.append(-569088*128**4*L)
    assert delta[1]==0 and delta[0]==-delta[2]!=0
    print("b19 differences at c-1,c,c+1",*delta)


def lift(pi,h=0):
    return sum(1<<x for x in range(128)
               if ((x>>4 & pi[x%16]).bit_count()^(h>>(x%16)))&1)


def products():
    p = [0,1,4,4,2,3,5,7,3,5,0,6,6,2,1,7]
    p2 = [0,6,3,1,1,4,4,5,0,3,5,7,6,7,2,2]
    r = [0,3,7,7,5,6,0,4,3,4,2,5,1,1,6,2]
    vals = []
    f0 = lift(p)
    H = records(f0)
    for mask in (f0,lift(p,9696),lift(p2),lift(r)):
        assert records(mask)==H
        a,t,_,_ = data(7,mask)
        vals.append((a,t))
        print("same star record",hex(mask),a,t)
    assert vals == [(5888,38912),(5888,47104),(6080,43008),(5760,43008)]
    for j in (1,2):
        u = 14*j*(6080-5888) + 43008-47104
        print("sign change, c",j,"delta Lambda",u)
    small = 0xd424a50325c4f464
    _,_,X,Y = data(6,small)
    assert Y==7*X and X
    print("common factor on 64 labels",hex(small),X,Y)
    u = lift([0,7,3,4,5,7,6,1,6,4,1,5,3,0,2,2])
    v = lift([0,2,5,6,5,0,1,2,1,4,7,6,3,4,3,7])
    assert records(u)==records(v)
    for x,y,c in ((u,v,4),(f0,lift(r),16)):
        a,t,A,B = data(7,x)
        b,s,U,V = data(7,y)
        assert 2*c*(A-U)*X+(B-V)*Y==0 and (A-U)*X!=0
        print("direct sum",hex(x),hex(y),"vertices",2*128*64+c,
              "c",c,"raw",a,t,b,s)
    # The number of Walsh magnitudes can change under these direct sums.
    assert len(set(walsh(64,small)))>3


if __name__ == "__main__":
    print("linear 3-flats on 128 points",sum(1 for _ in flats(7)))
    for row in PAIRS:
        compare(*row)
    products()
