"""Check compressed counts against the 192 original operations on columns."""
from collections import Counter
from itertools import combinations_with_replacement
from argparse import ArgumentParser
from pathlib import Path
from math import comb
from k4 import counts, parts
from circles import orbit
if not __debug__:
    raise RuntimeError("Keep assertions enabled")
root = Path(__file__).resolve().parents[1]/"results"


def data(p):
    for line in p.read_text(encoding="ascii").splitlines():
        name,*z = line.split()
        n,k,labels,pairs,I,V,U,M = map(int,z[:8])
        H = {int(a):int(b) for a,b in (s.split(":") for s in z[8:])}
        assert sum(H.values()) == V and max(H) == M and H.get(1,0)==U
        assert sum(a*b for a,b in H.items()) == I
        if name=="tri":
            b = (n-k)//4
            a = n-3*b
            assert a-b == k != 0
            fix = (b//2+1 if a%2==b%2==0 else 0)
            assert 2*I == (a+1)*comb(b+3,3)+fix
            assert (a+1)*labels-pairs <= V*2 <= (a+1)*labels-pairs+(b+1)**2
        else:
            assert name=="flat" and k==labels==pairs==0
        yield name,n,k,H


def cases(name,n,k):
    if name=="flat":
        for y in range(n//4+1):
            for x in parts(n-4*y):
                yield x,(y,)*4
        return
    b = (n-k)//4
    a = n-3*b
    for i in range(a+1):
        for j,l,r in combinations_with_replacement(range(b+1),3):
            yield (i,j,l,r),(a-i,b-j,b-l,b-r)


def test(path,small):
    num = labels = 0
    for name,n,k,H in data(path):
        if n>small:
            continue
        orbits = {}
        for x,y in cases(name,n,k):
            labels+=1
            w = counts(x,y)
            assert orbits.setdefault(orbit(x,y),w)==w
        J = Counter(Counter(orbits.values()).values())
        assert J==H,(name,n,k,J,H)
        num+=1
    assert num==sum(2+n//3-(n%4==0) for n in range(5,small+1))
    print("192 operations on 8 types, through n=",small, "cases",num,"inputs",labels)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--quick",action="store_true")
    p.add_argument("--small",type=Path,default=root/"equal_rows_small.txt")
    p.add_argument("--big",type=Path,default=root/"equal_rows.txt")
    opt=p.parse_args()
    test(opt.small,14 if opt.quick else 40)
    rows=list(data(opt.big))
    assert {n for f,n,k,H in rows if f=="tri"}=={
        6,12,18,24,30,36,48,60,72,96,120,144,192,240,384,768,1536,
        3072,6144,12288,24576}
    print("Distribution identities",len(rows))
    print("PASS")
