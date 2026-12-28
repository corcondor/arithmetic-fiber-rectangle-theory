"""Exact checks on the all-positive completion of the character construction.

Bit i of f gives f(i), f(0)=0. Column q is the second physical column labelled 0.
coefficient() enumerates the positions of the rows and columns on an actual
cycle. It does not call any matching formula. All arithmetic is integral.
"""
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import perm
from operator import xor
if not __debug__:
    raise RuntimeError("Run without -O")


def walsh(q,f):
    v=[1-2*((f>>i)&1) for i in range(q)]
    m=1
    while m<q:
        for j in range(0,q,2*m):
            for i in range(j,j+m):
                a,b=v[i],v[i+m]
                v[i],v[i+m]=a+b,a-b
        m*=2
    return v


def defects(q,f):
    """Numbers of XOR-zero nonzero subsets of sizes 3,4,5,6 with odd f-sum."""
    assert q>=4 and q&(q-1)==0 and 0<=f<1<<q and f&1==0
    ans=[0]*7
    for g,sgn in ((0,1),(f,-1)):
        for h,m in Counter(walsh(q,g)).items():
            a,b=1,h-1
            for d in range(2,7):
                z,r=divmod((h-1)*b-(q-d+1)*a,d)
                assert not r
                ans[d]+=sgn*m*z
                a,b=b,z
    assert not any(a%(2*q) for a in ans)
    return tuple(a//(2*q) for a in ans[3:])


def slow_defects(q,f):
    res=[]
    for k in range(3,7):
        z=0
        for I in combinations(range(1,q),k):
            if reduce(xor,I)==0 and sum((f>>i)&1 for i in I)%2:
                z+=1
        res.append(z)
    return tuple(res)


@lru_cache(None)
def injections(q,weights):
    """Sum over distinct row labels of a product of characters.
    Sum freely over the first row, then subtract its coincidences with
    each of the other, mutually distinct rows."""
    if not weights:
        return 1
    a,tail=weights[0],weights[1:]
    if not a:
        return (q-len(tail))*injections(q,tail)
    s=0
    for i,v in enumerate(tail):
        b=tuple(sorted(tail[:i]+(a^v,)+tail[i+1:]))
        s-=injections(q,b)
    return s


@lru_cache(None)
def coefficient(q,j,fixed):
    """Signed cycle-sum coefficient for exactly these odd physical columns.
    Position 0 is fixed[0], position 1 is a row and position -1 is a column.
    This selects one orientation and one origin of every relevant cycle."""
    assert len(set(fixed))==len(fixed) and max(fixed)<=q
    pool=tuple(i for i in range(q+1) if i not in fixed)
    ans=0
    for pattern in product((0,1), repeat=j-3):
        row=(0,1)+pattern+(0,)
        if sum(row)>q or j-sum(row)>q+1:
            continue
        col=[[],[],[]]
        for i,x in enumerate(row):
            if not x:
                col[row[i-1]+row[(i+1)%j]].append(i)
        if len(col[1])!=len(fixed):
            continue
        free=perm(len(pool)-len(col[2]),len(col[0]))
        nbr=[tuple(k for k in (i-1,(i+1)%j) if not row[k]) for i,t in enumerate(row) if t]
        labels=[0]*j
        labels[0]=fixed[0]%q
        for p in permutations(fixed[1:]):
            for i,x in zip(col[1][1:],p):
                labels[i]=x%q
            for aux in permutations(pool,len(col[2])):
                for i,x in zip(col[2],aux):
                    labels[i]=x%q
                w=tuple(sorted(reduce(xor,(labels[i] for i in pair),0) for pair in nbr))
                ans+=free*injections(q,w)
    return ans


def mono(q,j,S):
    """Coefficient of product of signs indexed by NONZERO labels S after f(0)=0."""
    if len(S)%2:
        return 2*coefficient(q,j,S+(0,))
    return coefficient(q,j,S)+(coefficient(q,j,S+(0,q)) if 3*(len(S)+2)<=2*j else 0)


def representatives(q):
    a=(1,2,3)
    b=(1,2,4,7)
    c=(1,2,4,8,15)
    d=(1,2,4,8,16,31)
    split=(1,2,3,4,8,12)
    return tuple(v if max(v)<q else () for v in (a,b,c,d,split))


def delta(q,f,j):
    """b_j(S_f)-b_j(S_0), valid through length 11."""
    assert 3<=j<=min(11,2*q+1)
    a,b,c,d=defects(q,f)
    split=a*((q-1)*(q-2)//6-a)-3*b
    assert 0<=split<=d
    z=0
    for S,m in zip(representatives(q),(a,b,c,d-split,split)):
        if m and 3*((len(S)+1)//2)<=j:
            assert S
            z+=m*mono(q,j,S)
    return z


def check_coefficients():
    for q in [4,8,16,32,64]:
        reps=representatives(q)
        for s in reps[:2]:
            if s:
                I=s+(0,) if len(s)==3 else s
                assert coefficient(q,6,I)==-6*q
                assert coefficient(q,7,I)==-12*q*(q-5)-6*q*q*int(0 in I)
        for s in reps[2:]:
            if s:
                I=s+(0,) if len(s)==5 else s
                assert coefficient(q,9,I)==240*q
                assert coefficient(q,10,I)==720*q*(q-8)+q*q*(240*int(0 in I)+72*int(s==reps[4]))
        print("q =",q, "physical coefficients for lengths 6,7,9,10 OK",flush=True)


def check_examples():
    cases=[(16,0x668,0xac8,7,-24576),
           (32,0xba6ace6c,0xcf3c17e4,9,368640),
           (64,0x19809c2d1a6bf9a0,0x17c04f66346e727a,10,-188743680)]
    for q,f,g,k,diff in cases:
        A,B=defects(q,f),defects(q,g)
        if q<=32:
            assert A==slow_defects(q,f) and B==slow_defects(q,g)
        got=[delta(q,f,j)-delta(q,g,j) for j in range(3,k+1)]
        assert got==[0]*(k-3)+[diff],got
        print("q =",q,"f =",hex(f),A,"g =",hex(g),B,
              "b_j(f)-b_j(g), j=3.."+str(k),got,flush=True)


def check_direct(path):
    records=0
    with open(path,encoding="ascii") as inp:
        for line in inp:
            q,f,*v=map(int,line.split())
            assert v[:9]==[delta(q,f,j) for j in range(3,min(11,2*q+1)+1)]
            records+=1
    assert records==136
    print("Compared",records,"complete signings by direct simple-path DP: OK")


if __name__=="__main__":
    import sys
    check_coefficients()
    check_examples()
    if len(sys.argv)>1:
        check_direct(sys.argv[1])
