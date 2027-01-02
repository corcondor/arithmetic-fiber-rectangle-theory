"""Test projected path counts by path partitions, independently of the arc recursion."""
import argparse
import math
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MASK = (1 << 64) - 1
PROBES = ((61,43,17,121,22,32,17),(103,14,38,93,72,10,37))

def rows(a,b,c):
    return [a+b+c,a-b+c,a+b-c,a-b-c]

def part(shape,g):
    colors = [i for i,v in enumerate(shape) for _ in range(int(v))]
    n = len(colors)
    def sign(i,j):
        u,v = sorted((i,j))
        return 1-2*((g>>(v*(v-1)//2+u))&1)
    # Orders of paths on every subset directly by permutations.
    @lru_cache(None)
    def path(mask):
        points = [i for i in range(n) if mask>>i&1]
        vals = {}
        for p in permutations(points):
            key = (colors[p[0]],colors[p[-1]])
            vals[key] = vals.get(key,0)+math.prod(sign(a,b) for a,b in zip(p,p[1:]))
        return vals

    checks = []
    for a,b,c,d,e,f,z in PROBES:
        x,y = rows(a,b,c),rows(d,e,f)
        den = math.prod(x)*math.prod(y)
        @lru_cache(None)
        def rec(mask):
            if not mask: return 1,1,1
            low = mask & -mask
            c0 = colors[low.bit_length()-1]
            tail = mask ^ low
            F,Q,T = rec(tail)
            Q *= 1+x[c0]*y[c0]
            sel = tail
            while sel:
                block = sel | low
                m = sel.bit_count()
                p = sum(t*x[i]*y[j] for (i,j),t in path(block).items())
                P = math.prod(x[colors[i]]*y[colors[i]] for i in range(n) if block>>i&1)
                # F removes every isolated-vertex factor. For a nontrivial
                # oriented path the division is exact after summing both ways.
                D,r,s = rec(mask ^ block)
                assert p*den**m % P == 0
                F += p*den**m//P * D
                Q += p*z**m*r
                T += (m+1)*math.factorial(m)*s
                sel = (sel-1)&tail
            return F,Q,T
        checks.append(rec((1<<n)-1))
    return tuple(v[i]&MASK for i in range(2) for v in checks),checks[0][2]

def totals(sh):
    counts=list(map(int,sh))
    g = [tuple(range(sum(counts[:i]),sum(counts[:i+1]))) for i in range(4)]
    n=sum(counts)
    P=tuple(combinations(range(n),2))
    v=0
    for h in product(*(permutations(x) for x in g)):
        s=sum(h,())
        unseen=set(P)
        r=0
        while unseen:
            r+=1
            e=next(iter(unseen))
            while e in unseen:
                unseen.remove(e)
                e=tuple(sorted(s[i] for i in e))
        v+=1<<r
    return v//math.prod(math.factorial(c) for c in counts)

def h2(u):
    return -u*math.log2(u)-(1-u)*math.log2(1-u)

def constants():
    eta,L=1/8192,52
    thin=(1-(L+2)*eta)*math.log2(128/3)-2*h2(eta)-h2(L*eta)
    thick=(2**17-1)*eta/2-2
    print("density bounds",thin,thick)
    assert min(thin,thick)>5.3 and 3/128 < 1/32
    # Also verify the entropy bound with no logarithms or floating point.
    # Scale by 10*8192 so that both entropy terms have integral exponents.
    m = 8192
    def fact(v):
        return v**v*(m-v)**(m-v)
    assert ((128**(m-L-2)*fact(1)**2*fact(L))**10 >
            (3**(m-L-2)*m**(3*m))**10 * (1 << (53*m)))
    for d in range(1,5):
        for e in range(d):
            p = e+1
            r = 2*p+(d-e)+d
            assert r <= 13 and r+p <= 26
    for h in range(2,15):
        for r in range(1,h):
            s = h-r-1
            assert r+s<=13 and h+s<=26
    assert 26+2*13 <= L and 2*L == 104
    for dim in range(2,10):
        # Non-coordinate linear form with two free signs, after fixing all others.
        assert max(sum(abs(a+b*x+c*y)==1 for x,y in product((-1,1),repeat=2))
                   for a,b,c in product(range(-dim,dim+1),repeat=3) if b*c)!=4

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--quick",action="store_true")
    args=p.parse_args()
    samples={}
    totals_seen=0
    for line in (ROOT/"results"/"plane_response.txt").read_text(encoding="utf8").splitlines():
        t=line.split()
        if t[0]=="sample":
            sh=t[1]
            samples.setdefault(sh,[]).append(tuple(map(int,t[2:])))
        else:
            sh=t[0]
            v=dict(zip(t[1::2],map(int,t[2::2])))
            n=sum(map(int,sh))
            assert v["signs"]==1<<math.comb(n,2)
            assert totals(sh)==v["orbits"]==v["full-with-b3"]
            assert v["values"]<=v["with-b3"]<=v["orbits"] and v["full"]<=v["orbits"]
            assert len(samples[sh])==3
            for g,*row in samples[sh][:(1 if args.quick else 3)]:
                observed,cnt=part(sh,g)
                assert observed==tuple(row),(sh,g,observed,row)
                assert cnt==v["forests"]
            totals_seen+=v["signs"]
            print(sh,"orbits",v["orbits"],"path partitions checked")
    assert set(samples)=={"1111","2111","3111","2211","4111","3211","2221"}
    assert totals_seen==64+1024+2*32768+3*(1<<21)
    print("all signings",totals_seen)
    constants()
    print("PASS")

if __name__=="__main__":
    main()
