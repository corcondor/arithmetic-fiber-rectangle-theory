"""Exact undiluted Ising multipliers for the 15-, 19- and 20-edge diagrams.
Python 3.10+. No floating point work. The longest calculation uses only
105 pairings at each degree, never a Hilbert space on 129 spins.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import lcm, prod
from spin import ring, bouquet, coeff, kappa


def match(items):
    if not items:
        yield ()
        return
    for j in range(1, len(items)):
        for rest in match(items[1:j]+items[j+1:]):
            yield ((items[0], items[j]),)+rest


def core(n=19,split=False):
    if split:
        assert n==20 and core(19)[-1]==(0,11)
        return core(19)[:-1]+[(0,12),(12,11)]
    assert n in (15,19,20)
    if n==15:
        return ([(i//2,4+i) for i in range(6)] +
                [(i,10) for i in range(3)] + [(1,2),(0,11)])
    if n==20:
        return ([(i,i+4) for i in range(4)] +
                [(i,j+8) for j in range(4) for i in range(4) if i!=j])
    return ([(i, i+4) for i in range(4)] +
            [(i, j+8) for j in range(3) for i in range(4) if i != j] +
            [(1, 2), (0, 11)])


def inc(edges):
    d = {}
    for i, edge in enumerate(edges):
        for v in edge:
            d[v] = d.get(v, 0) | (1 << i)
    return d


def cost(S, masks):
    """The sum of the numbers of open time intervals across the gap."""
    return sum(min((S & a).bit_count(), (a & ~S).bit_count()) for a in masks)


def integral(edges):
    """Generic slow rational recurrence for small 2,4-valent examples."""
    masks = list(inc(edges).values())
    out = [Q(1)]
    full = (1 << len(edges)) - 1
    for S in range(1, full+1):
        w = sum(out[S ^ (1 << i)] for i in range(len(edges)) if S >> i & 1)
        out.append(w / (cost(S, masks) if S != full else 1))
    return out[-1]


def direct(edges):
    """Signed sum over vertex splittings by the spin eigenvector recurrence."""
    nodes = inc(edges)
    assert set(a.bit_count() for a in nodes.values()) <= {2, 4}
    choices = []
    for v, bits in nodes.items():
        if bits.bit_count()==4:
            assert max(nodes) < 32
            links = [i for i in range(len(edges)) if bits >> i & 1]
            choices.append([()] + [tuple((i,v) for i in pair)
                                    for pair in combinations(links[1:], 2)])
    z = Q()
    for selected in product(*choices):
        new = set().union(*selected)
        split = [tuple(v+32 if (i,v) in new else v for v in e)
                 for i,e in enumerate(edges)]
        z += (-1)**sum(bool(s) for s in selected)*coeff(split)
    assert z == -(-2)**len(choices)*integral(edges)
    return z


def test():
    for j in range(3, 11):
        assert integral(ring(j)) == kappa(j)
    print("rings 3..10 OK")
    examples = [ring(4), bouquet(3,3), bouquet(3,4),
                [(v,w) for v in range(2) for w in range(2,6)],
                [(0,1),(1,2),(2,0),(0,3),(3,1),(1,4),(4,2),(2,5),(5,0)]]
    for ed in examples:
        print("edges",len(ed),"quartic",sum(m.bit_count()==4 for m in inc(ed).values()),
              "split coefficient", direct(ed))


def prepare(n,split=False):
    """Reuse the first n-4 edges and their endpoint masks for all matchings."""
    masks = inc(core(n,split))
    assert set(masks)==set(range(12+int(split)))-({3} if n==15 else set())
    before = [[] for _ in range(1+n//2)]
    for S in range(1 << (n-4)):
        i = S.bit_count()
        if i>n//2:
            continue
        half = i
        full = 0
        for v,mask in masks.items():
            r = (S & mask).bit_count()
            cap = (mask.bit_count()+int(4<=v<12))//2
            half -= max(0,r-cap)
            if 4<=v<12 and r>=cap:
                full |= 1 << (v-4)
        pred = tuple(S^(1<<a) for a in range(n-4) if S>>a&1)
        before[i].append((S,half,full,pred))
    return before


def total(n, before, pairing, audit=False, split=False):
    """For odd size leave the middle edge free. For 20 cut the middle gap.

    For a prefix of size i <= n/2 the denominator is even, at most 2i.
    Scale the sum by prod_{a=1}^i lcm(2,4,...,2a).
    """
    mid = n//2
    allbase = (1<<(n-4))-1
    masks = [sum(1 << (v-4) for v in e) for e in pairing]
    lev = [1]+[lcm(*range(2,2*i+1,2)) for i in range(1,mid+1)]
    f = [[0]*(allbase+1) for _ in range(16)]
    f[0][0] = 1
    if audit:
        vertex = list(inc(core(n,split)+list(pairing)).values())
    def setup(A):
        return A.bit_count(), sum(masks[t] for t in range(4) if A>>t&1)
    for A,row in enumerate(f):
        k,added = setup(A)
        children = [f[A^(1<<t)] for t in range(4) if A>>t&1]
        for count in range(int(k==0),mid-k+1):
            mult = lev[k+count]
            for S,h,sat,pred in before[count]:
                length = 2*(h+k-(sat&added).bit_count())
                if audit:
                    assert length == cost(S|(A<<(n-4)),vertex)
                assert 0<length<=2*(k+count) and mult%length==0
                subtotal = 0
                for j in pred:
                    subtotal += row[j]
                for r in children:
                    subtotal += r[S]
                row[S] = subtotal*(mult//length)
    z = 0
    for A,row in enumerate(f):
        k,added = setup(A)
        comp = f[A^15]
        if n%2==0:
            for S,h,sat,_ in before[mid-k]:
                # Both halves include the middle gap. Undo one denominator.
                length = 2*(h+k-(sat&added).bit_count())
                z += row[S]*comp[S^allbase]*length
        else:
            gone = [f[(A^15)^(1<<t)] for t in range(4) if not A>>t&1]
            for S,_,_,_ in before[mid-k]:
                J = S^allbase
                rem = J
                subtotal = 0
                while rem:
                    bit = rem&-rem
                    subtotal += comp[J^bit]
                    rem ^= bit
                for r in gone:
                    subtotal += r[J]
                z += row[S]*subtotal
    return Q(z,prod(lev)**2)


def representative(n, M, split=False):
    """Only use simultaneous permutations preserving all unpaired edges."""
    if n==15:
        return M
    reps = []
    for p in permutations(range(4)):
        if (n==19 or split) and (p[0]!=0 or p[3]!=3):
            continue
        # The indices of the leaf and the opposite triple both follow p.
        f = tuple(4*k+x for k in range(3) for x in p)+(12,)
        def rename(P):
            return tuple(sorted(tuple(sorted((f[i],f[j]))) for i,j in P))
        assert rename(core(n,split))==tuple(sorted([tuple(sorted(e)) for e in core(n,split)]))
        reps.append(rename(M))
    return min(reps)


def main():
    test()
    masses = {}
    for n,split in ((15,False),(19,False),(20,False),(20,True)):
        print("edge count",n,"subdivided",split)
        before = prepare(n,split)
        values = []
        cache = {}
        for j,M in enumerate(match(tuple(range(4,12)))):
            key = representative(n,M,split)
            if key not in cache:
                cache[key] = total(n,before,key,j==0,split)
            I = cache[key]
            assert I>0
            if j==0:
                print("direct gap-count audit for first matching OK",I)
            values.append(I)
        assert len(values)==105
        print("matchings",len(values),"orbits",len(cache),"distinct masses",len(set(values)))
        print("minimum",min(values),"maximum",max(values))
        print("sum of integrals",sum(values))
        masses[n,split] = sum(values)
        if n==15:
            C = sum(values)/3
            print("undiluted multiplier",C)
            print("ratio to b15 multiplier",C/39)
            print("delta e15 at q=32, delta I=1006632960",-C*1006632960)
        elif n==19:
            C = 168*128*sum(values)
            print("undiluted multiplier",C)
            print("ratio to b19 multiplier",C/7967232)
            print("delta e19 at q=64, delta nu=512",-C*64**4*512)
            assert C==Q(25384569633810979669,41278242816)
    C = 112*256*masses[20,False]
    L = 168*128*masses[20,True]
    print("undiluted multipliers for affine, linear",C,L)
    assert 0<C<7*L and C!=2*L
    assert masses[20,True]>masses[19,False]
    print("determinant sign test, C-2L",C-2*L)
    print("delta e20 at q=64, linear 512, affine 4096",64**4*(C*4096-64*L*512))


if __name__ == "__main__":
    main()
