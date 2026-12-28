"""Finite checks of the combinatorial and algebraic steps in §§20 and 26.
No floating-point arithmetic. These checks do not purport to verify limits.
Run with Python 3.10+ and assertions enabled."""
from collections import Counter
from fractions import Fraction as Fr
from itertools import permutations, product
from math import factorial
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")


def edge(i,j):
    return min(i,j),max(i,j)


def edges(seq):
    return [edge(i,j) for i,j in zip(seq, seq[1:])]


def grouping(j):
    rest=list(range(1,j-1))
    groups=[]
    while rest:
        length=2+len(rest)%2
        groups.append(tuple(rest[:length]))
        del rest[:length]
    return groups


def comb_check(j, fixed):
    # P=0, Q=j-1. When fixed, only edge (1,Q) is changed.
    groups=grouping(j)
    mandatory=set(sum((edges(g) for g in groups),[]))
    assert len(mandatory)+1==(j+1)//2
    freq=Counter()
    # Enumerate oriented paths from P to Q. Closing them by the Y-edge
    # counts each undirected cycle once. Include every shorter length.
    for length in range(3,j+1):
        for middle in permutations(range(1,j-1),length-2):
            route=(0,)+middle+(j-1,)
            E=set(edges(route))
            if fixed and (1,j-1) not in E:
                continue
            if mandatory<=E:
                assert length==j
                freq[route]+=1
    # Independently permute blocks and reverse them.
    expected=Counter()
    for order in permutations(groups):
        for orientations in product((1,-1),repeat=len(groups)):
            route=(0,)+sum((g[::d] for g,d in zip(order,orientations)),())+(j-1,)
            if not fixed or route[-2]==1:
                expected[route]+=1
    s=len(groups)
    assert expected==freq
    assert sum(freq.values())==factorial(s-fixed)*2**(s-fixed)
    # Exact elimination: in each successive sum, the selected connector
    # occurs iff the desired oriented block is next.
    for route in freq:
        current=list(freq)
        for i,e in enumerate(edges(route)):
            if e in mandatory or (fixed and e==(1,j-1)):
                continue
            keep=[r for r in current if e in edges(r)]
            assert set(keep)=={r for r in current if r[:i+2]==route[:i+2]}
            current=keep
            if i==0 and fixed and s==1:
                break
        assert current==[route]
    return sum(freq.values())


def parity_check(rng,j):
    # After keeping a single order, evaluate its signed, masked path sum
    # both by direct enumeration and using the two-component recurrence.
    sizes=[1,4]+[2]*(j-2)
    vertices=[range(sum(sizes[:i]),sum(sizes[:i+1])) for i in range(j)]
    weight,mask={},{}
    for i in range(j-1):
        for a,b in product(vertices[i],vertices[i+1]):
            weight[a,b]=rng.choice((-1,0,1))
            mask[a,b]=0 if i==0 else rng.randrange(2)
    # The closing edges to the root have positive D sign.
    actual={a:[0,0] for a in vertices[-1]}
    for seq in product(*vertices):
        p,value=0,1
        for e in edges(seq):
            p^=mask[e]
            value*=weight[e]
        actual[seq[-1]][p]+=value
    X={0:[1,0]}
    for layer in vertices[1:]:
        Y={v:[0,0] for v in layer}
        for v in layer:
            for u in X:
                for z in (0,1):
                    Y[v][z^mask[u,v]]+=weight[u,v]*X[u][z]
        X=Y
    assert X==actual


def trig_checks():
    # x,y stand for sin^2 u, sin^2 v. Recover coefficients of the
    # polynomial identity by testing a unisolvent rational grid.
    for x,y in product([Fr(i,9) for i in range(10)],repeat=2):
        p=(1-(x+y)/2+x*y)**2-x*(1-x)*y*(1-y)
        q=(1-x/2)**2*(1-y/2)**2
        assert p-q==x*y*(8+4*x+4*y-x*y)/16>=0
    # Rational unit-circle points: direct verification of the comparison
    # for an offset and several correlated linear forms in one sign.
    def mul(a,b):
        return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def rot(t):
        return ((1-t*t)/(1+t*t),2*t/(1+t*t))
    def value(coeff,offset,z):
        x=Fr(1)
        for c,d in zip(coeff,offset):
            a=rot(d)
            for _ in range(abs(z)):
                a=mul(a,rot(c if z>0 else -c))
            x*=a[0]**2
        return x
    for v in product([Fr(-1,5),Fr(1,3),Fr(7,10),Fr(5,2)],repeat=4):
        c,d=v[:2],v[2:]
        ym,yp=(value(c,(Fr(0),Fr(0)),z) for z in (-2,2))
        bound=(6+ym+yp)/8
        assert (value(c,d,-1)+value(c,d,1))/2<=bound
        assert (value(c,d,-2)+2*value(c,d,0)+value(c,d,2))/4<=bound


if __name__=="__main__":
    rng=Random(20261228)
    for j in range(4,11):
        counts=[comb_check(j,c) for c in (False,True)]
        for _ in range(80):
            parity_check(rng,j)
        print("length",j,"paths, forced-edge paths",*counts,"80 parity sums OK",flush=True)
    trig_checks()
    print("joint sine moment identity and offset comparison OK")
