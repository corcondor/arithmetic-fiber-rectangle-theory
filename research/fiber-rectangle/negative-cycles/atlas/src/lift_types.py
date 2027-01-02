"""Compare a few signings by lifting the relation types of their small subsets.
Writes seeds for phase_coeff.cpp on stdout. Progress and orbit checks go to stderr.
No traversal of all signings in dimension 6, no isomorphism software.
"""
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations
from math import comb, factorial
from operator import xor
import sys
if not __debug__: raise RuntimeError("enable assertions")

F=0x4842204080100ac8
G=0x925026000404c010
def vector(f):
    return tuple(i for i in range(f.bit_length()) if f>>i&1)
def bits(A):
    return sum(1<<p for p in A)

def rel(A):
    span={0:0}
    kernel=[0]
    for i,p in enumerate(A):
        if p in span:
            r=(1<<i)^span[p]
            kernel+= [j^r for j in kernel]
        else:
            span.update({v^p:c|(1<<i) for v,c in span.items()})
    assert len(span)*len(kernel)==1<<len(A)
    # At most 64 relations for 10 distinct points. Keep separate base-128
    # digits for their sizes. This is only a filter for exact equivalence.
    assert len(kernel)<128
    counts={v:0 for v in A}
    for c in kernel[1:]:
        j=1<<(7*c.bit_count())
        while c:
            counts[A[(c&-c).bit_length()-1]]+=j
            c&=c-1
    return span,counts

def same(A,B,va,vb):
    # A bijection preserving the complete relation space, tested by extending
    # a linear map on independent points. Check all forced images after each step.
    order=sorted(A,key=lambda x:list(va.values()).count(va[x]))
    def go(phi):
        if all(z in phi for z in A):return True
        z=next(x for x in order if x not in phi)
        used=set(phi.values())
        for y in B:
            if y in used or vb[y]!=va[z]:continue
            ext={x^z:v^y for x,v in phi.items()}
            if all(va.get(x)==vb.get(v) for x,v in ext.items()) and go(phi|ext):
                return True
        return False
    return go({0:0})

class Orbits:
    def __init__(self,q):
        self.q=q
        self.store={}
        self.by=defaultdict(list)
        self.v=[]
        self.span=[]
        self.score=[]
    def index(self,A,insert=True):
        n=bits(A)
        if n in self.store:return self.store[n]
        V,f=rel(A)
        key=(len(V),tuple(sorted(f.values())))
        for j in self.by[key]:
            if same(A,self.v[j],f,self.score[j]):
                self.store[n]=j
                return j
        assert insert,A
        j=len(self.v)
        self.v.append(A)
        self.span.append(V)
        self.score.append(f)
        self.by[key].append(j)
        self.store[n]=j
        return j

def emit(m,fg,D=10):
    q=1<<m
    orb=Orbits(q)
    assert orb.index(())==0
    ways=Counter({0:1})
    up={}
    # Vectors indexed by t at each stage h. The entries count chains which
    # began with a t-subset of the negative support. At height h each final
    # superset has been reached (h-t)! times.
    chains=[{}]
    negs=[vector(x) for x in fg]
    assert all(x>0 and x%2==0 and x.bit_length()<=q for x in fg)
    for h in range(1,D+1):
        for i in ways:
            A=orb.v[i]
            d=Counter()
            for x in orb.span[i]:
                if x and x not in A:
                    d[orb.index(tuple(sorted(A+(x,))))]+=1
            if len(orb.span[i])<q:
                x=next(k for k in range(1,q) if k not in orb.span[i])
                d[orb.index(tuple(sorted(A+(x,))))]+=q-len(orb.span[i])
            assert sum(d.values())==q-h
            up[i]=d
        def lift(values):
            out=Counter()
            for i,n in values.items():
                for j,r in up[i].items():
                    out[j]+=r*n
            return out
        ways=lift(ways)
        assert all(v%h==0 for v in ways.values())
        ways=Counter({j:v//h for j,v in ways.items()})
        assert sum(ways.values())==comb(q-1,h)
        sums=0
        chains=[lift(t) for t in chains]
        chains.append(Counter(orb.index(A,False) for A in combinations(negs[0],h)))
        # Keep just the signed differences from now on: the h=0 chains
        # cancel. The other columns already store differences.
        chains[h].subtract(orb.index(A,False) for A in combinations(negs[1],h))
        for t,c in enumerate(chains):
            assert all(y%factorial(h-t)==0 for y in c.values())
            assert sum(c.values())//factorial(h-t)==(comb(len(negs[0]),t)-comb(len(negs[1]),t))*comb(q-1-t,h-t)
        count=changed=dsum=0
        for j,w in ways.items():
            V=orb.v[j]
            if reduce(xor,V,0):continue
            count+=1
            sums+=w
            v=sum((-2)**t*(c.get(j,0)//factorial(h-t)) for t,c in enumerate(chains))
            assert v%2==0 and abs(v)<=2*w
            delta=-v//2
            dsum+=delta
            if delta:
                changed+=1
                print(m,h,bits(V),w,delta,flush=True)
        assert q*sums==comb(q-1,h)+(q-1)*sum((-1)**a*comb(q//2,a)*comb(q//2-1,h-a) for a in range(h+1))
        print(h,len(ways),count,sums,changed,dsum,file=sys.stderr,flush=True)
        assert dsum==0
if __name__=="__main__":
    emit(6,(F,G))
