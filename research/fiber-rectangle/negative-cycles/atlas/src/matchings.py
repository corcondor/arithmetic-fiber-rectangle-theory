"""Independent coefficient check on K_65, using fixed physical supports.
Generate results/orbits.txt with orbits.cpp first. No Walsh interpolation here."""
from itertools import combinations,permutations
from math import comb, factorial, perm
from pathlib import Path
from rectangles import injections, coefficient
if not __debug__:raise RuntimeError("Keep assertions enabled.")

def match(items):
    if not items:
        yield ()
        return
    a=items[0]
    for j,b in enumerate(items[1:],1):
        for suffix in match(items[1:j]+items[j+1:]):
            yield ((a,b),)+suffix

def weak(n,k):
    if k==1:
        yield (n,)
    else:
        for i in range(n+1):
            for w in weak(n-i,k-1):yield (i,)+w

def via_paths(q,j,S):
    """S names physical odd columns; 0 and q are different.
    Match the endpoints through row paths. Every path has a fixed orientation.
    The remaining column paths are paired to form a single alternating circuit.
    """
    k=len(S)//2
    assert len(S)==2*k and k>=2 and len(set(S))==2*k
    if j<3*k:return 0
    pool=[i for i in range(q+1) if i not in S]
    ways=2**(k-1)*factorial(k-1)
    total=0
    for pairs in match(S):
        for d in range(min(q-k,j-3*k)+1):
            # d extra rows give d gaps where a two-crossing column may enter
            for lens in weak(d,k):
                wt=[]
                gaps=[]
                for (a,b),l in zip(pairs,lens):
                    t=len(wt)
                    wt.extend([0]*(l+1))
                    wt[t]^=a%q
                    wt[-1]^=b%q
                    gaps.extend(range(t,t+l))
                for m in range(min(j-3*k-d,d)+1):
                    h=j-3*k-d-m
                    if h+m>len(pool):continue
                    scale=ways*comb(h+k-1,k-1)*perm(len(pool)-m,h)
                    for G in combinations(gaps,m):
                        for P in permutations(pool,m):
                            u=wt.copy()
                            for i,x in zip(G,P):
                                u[i]^=x%q
                                u[i+1]^=x%q
                            total+=scale*injections(q,tuple(sorted(u)))
    return total

def effective(j,T):
    if len(T)%2:return 2*via_paths(32,j,T+(0,))
    return via_paths(32,j,T)+via_paths(32,j,T+(0,32))

def main(data):
    # Compare two position models that count physical supports.
    for q,j,S in [(4,7,(0,1,2,3)),(8,9,(1,2,4,7)),(8,10,(0,1,2,4,7,8)),
                  (16,10,(0,1,2,4,8,15)),(16,12,(1,2,3,4,5,6,7,0))]:
        assert coefficient(q,j,S)==via_paths(q,j,S)
    print("Cycle-position enumeration and matching enumeration agree on five checks.")
    diff=[0]*16
    size=[0]*11
    for line in Path(data).read_text().splitlines():
        r,mask,count,change=map(int,line.split())
        S=tuple(i for i in range(1,32) if mask>>i&1)
        assert len(S)==r
        size[r]+=count
        if not change:continue
        assert r>=7
        a=[effective(j,S) for j in range(12,16)]
        print(r,hex(mask),count,change,'coeff',*a,flush=True)
        for j,h in enumerate(a,12):diff[j]+=h*change
        injections.cache_clear()
    # Number of XOR-zero sets by character averaging.
    for r in range(3,11):
        check=comb(31,r)+31*sum((-1)**i*comb(16,i)*comb(15,r-i) for i in range(r+1))
        assert check==size[r]*32
    print('Support sizes checked, r = 3..10',size[3:])
    print('b_j(f) - b_j(g), lengths 3..15',diff[3:])
    assert not any(diff[:15]) and diff[15]==-39258685440
if __name__=='__main__':
    import sys
    main(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'results'/'orbits.txt')
