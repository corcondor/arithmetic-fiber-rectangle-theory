"""Python 3.10+. Standalone or pass a path to core/finite as argument."""
from direct_311 import anchors,prime,here
from pathlib import Path
from math import prod
import sys
F=[q for q in range(11,10001) if prime(q) and q not in (13,19,509)]+[14407]
assert prime(14407) and len(F)==1223
L,seeds=anchors()
def table(p):
    return [list(map(int,s.split())) for s in p.read_text().splitlines() if s]
def source(base):
    for f in ('Pock.txt','anchorparts.txt'):
        assert (base/'twelfth'/f).read_bytes()==(here/f).read_bytes()
    roots={}
    S=set().union(*seeds.values())
    for f in ('sixth/spectrum.txt','seventh/primes.txt','eighth/primes.txt'):
        for row in (base/f).read_text().splitlines():
            a,b=row.split('|')
            p,_,_,_,*U=map(int,a.split())
            W=list(map(int,b.split()))
            assert p not in roots
            roots[p]=set(U),set(W)
            if any(j<=24 for j in U+W):S.add(p)
    assert list(sorted(roots))==[p for p in range(5,10001) if prime(p)]
    Z=[{p:{0,p-1} for p in F} for _ in (0,1)]
    for p in (5,7,13,19,509):
        for z in Z:z[p]={0,p-1}.union(*roots[p])
    seen=set()
    for p,r,t,x,b,c in table(base/'seventeenth'/'cells.txt'):
        assert (p,r) not in seen
        seen.add((p,r))
        if p not in F:continue
        U,W=roots[p]
        assert (t==1 and r in U-W) or (t==2 and r in W-U)
        if not b:
            assert x
            continue
        for e in (0,1):
            if t!=2 or r%2!=e:Z[e][p].add(r)
    assert seen=={(p,r) for p,(U,W) in roots.items() if p>=11 for r in U|W}
    extra=table(base/'thirteenth'/'anchors32.txt')
    assert [p for p,*u in extra]==[p for p in range(10001,32001) if prime(p)]
    assert [(p,u) for p,*u in extra if u]==[(11423,[15]),(19543,[15]),(26489,[20])]
    S.update(p for p,*u in extra if u)
    d={(p,r):v for p,r,v in table(base/'thirteenth'/'discrepancies.txt')}
    assert set(d)=={(p,r) for p,(U,W) in roots.items() for r in W}
    assert sorted((p,r) for (p,r),v in d.items() if not v and r<=24)==[(5,3),(7,1),(13,5)]
    # (13,5) has nonzero third discrepancy as recorded separately in XIII.
    rows=table(base/'fourteenth'/'residues.txt')
    assert [(p,r) for p,r,a,b in rows]==[(p,r) for p in range(5,100001) if prime(p) for r in (1,2,3)]
    assert all(0<=a<p and (0<=b<p if not a else b==-1) for p,r,a,b in rows)
    assert [(p,r) for p,r,a,b in rows if not a and not b]==[(5,3),(7,1)]
    return [sorted(S)]+[[e,p,*sorted(s)] for e,z in enumerate(Z) for p,s in sorted(z.items())]
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions')
    assert source(Path(sys.argv[1]))==table(here/'rows.txt')
    print('All input tables agree.')
