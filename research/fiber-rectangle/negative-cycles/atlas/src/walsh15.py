"""Exact tests of the Walsh moment criterion, the exceptional term at length 15,
and sparse flips whose first difference occurs at any 3k or 3k+1.
Python 3.10+; no third-party packages."""
from collections import Counter
from fractions import Fraction as R
from itertools import combinations, product
from math import factorial as fac
from functools import reduce
from operator import xor
from pathlib import Path
from rectangles import walsh
from matchings import via_paths,match

if not __debug__:raise RuntimeError("Keep assertions enabled.")

def transform(v):
    v=list(v)
    step=1
    while step<len(v):
        for k in range(0,len(v),step*2):
            for i in range(k,k+step):
                x,y=v[i],v[i+step]
                v[i],v[i+step]=x+y,x-y
        step*=2
    return v

def invariant(q,f):
    w=walsh(q,f)
    x=transform(a*a for a in w)
    y=transform(a**3 for a in w)
    return sum((1-2*((f>>i)&1))*u*u*(v+3*u) for i,(u,v) in enumerate(zip(x,y)))

def slow(q,f):
    w=walsh(q,f)
    return sum(w[x]**2*w[y]**2*w[z]**2*(w[z]+3)*w[x^y^z] for x,y,z in product(range(q),repeat=3))

def moments(q,f):
    w=walsh(q,f)
    return [sum(x**i for x in w) for i in range(11)]

def at_k(k,w):
    """Differences of b_{3k} and b_{3k+1} given equality through moment 2k-2.
    For k=5, this omits the extra invariant at length 15.
    """
    q=w[0]
    mu=(-1)**(k-1)*fac(k-1)
    b=-R(mu,4*k)*(w[2*k]+2*k*w[2*k-1])
    return b,k*(q+1-3*k)*b-q*mu*w[2*k-1]

def direct_checks():
    files=Path(__file__).resolve().parents[1]/"results"
    seen={}
    n=0
    for line in (files/"walsh_direct.txt").read_text().splitlines():
        q,f,*row=map(int,line.split())
        assert len(row)==min(15,2*q+1)-2
        w=moments(q,f)
        sig=invariant(q,f)
        assert sig==slow(q,f)
        for g,(r,v,s) in seen.setdefault(q,{}).items():
            n+=1
            for k in range(2,6):
                if 3*k>len(row)+2:break
                d=2*k
                assert (row[:3*k-3]==r[:3*k-3])==(w[:d-1]==v[:d-1])
                if w[:d-1]!=v[:d-1]:break
                b,c=at_k(k,w)
                B,C=at_k(k,v)
                assert row[3*k-3]-r[3*k-3]==b-B-(39*(sig-s) if k==5 else 0)
                if 3*k+1<=len(row)+2:
                    assert row[3*k-2]-r[3*k-2]==c-C
                    assert (row[:3*k-1]==r[:3*k-1])==(w[:d+1]==v[:d+1])
        seen[q][f]=(row,w,sig)
    assert (len(seen[4]),len(seen[8]))==(8,128)
    print("Direct cycle DP, all pairs at q=4,8:",n,"OK")

def count_hubs():
    """Enumerate ordered cyclic patterns, row partitions and a column merge.
    A row is a slot. The eight odd column endpoints give occurrences at the
    first and last slots of each of four runs. One extra column in a gap.
    """
    total=Counter()
    for size in product((1,2,3),repeat=4):
        if sum(size)!=6:continue
        slots,gaps=[],[]
        a=0
        for t in size:
            slots.extend([a,a+t-1])
            gaps.extend(range(a,a+t-1))
            a+=t
        assert a==6 and len(gaps)==2
        for i in gaps:
            for m in match(tuple(range(6))):
                label={x:j for j,u in enumerate(m) for x in u}
                for c,x in enumerate(slots):
                    hit={label[x],label[i],label[i+1]}
                    if len(hit)<3:continue
                    count=Counter(label[u] for k,u in enumerate(slots) if k!=c)
                    if sorted(count.values())==[2,2,3]:total[max(size)]+=1
    assert total=={3:240,2:384} and sum(total.values())==8*78
    print("Length 15 proper triple contacts",dict(total),"/ 8 =",sum(total.values())//8)

def regular_cases():
    for q,f,g,j,answer in [(16,0x668,0xac8,7,-24576),
                            (32,0xba6ace6c,0xcf3c17e4,9,368640),
                            (64,0x19809c2d1a6bf9a0,0x17c04f66346e727a,10,-188743680)]:
        w,v=moments(q,f),moments(q,g)
        k=j//3
        assert w[:2*k-1]==v[:2*k-1]
        diff=[a-b for a,b in zip(at_k(k,w),at_k(k,v))]
        assert not any(diff[:j%3]) and diff[j%3]==answer
        print("q",q,"first difference at",j,"value",answer)
    q,f,g=32,0x33acff94,0x655bcbba
    assert sorted(walsh(q,f))==sorted(walsh(q,g))
    s,t=invariant(q,f),invariant(q,g)
    assert s==slow(q,f) and t==slow(q,g) and -39*(s-t)==-39258685440
    print('q',q,hex(f),hex(g),'spectrum',sorted(Counter(walsh(q,f)).items()))
    print('I values',s,t,'difference at 15',-39*(s-t))

def sparse_sets(k):
    """Three groups of k-1, k, k vectors, each with the same nonzero sum.
    Use the first 3k-4 basis vectors for the private entries and one for the sum.
    """
    m=3*k-2
    a=1<<(m-2)
    start=0
    x=[]
    for b in (k-1,k,k):
        t=[1<<i for i in range(start,start+b-1)]
        start+=b-1
        x.extend(t+[reduce(xor,t,a)])
    assert start==m-2
    y=[1<<i for i in range(m)]+[(1<<m)-1]
    return 1<<m,x,y

def sparse_check():
    for k in range(2,6):
        q,x,y=sparse_sets(k)
        assert 0 not in x and len(set(x))==len(y)==3*k-1
        for L,expected in [(x,Counter({2*k-1:2,2*k:1})),(y,Counter())]:
            assert Counter(h for h in range(1,2*k+1) for s in combinations(L,h)
                           if not reduce(xor,s,0))==expected
        val=(-1)**(k-1)*2**(2*k-2)*fac(2*k-1)*fac(k-1)*q
        f,g=(sum(1<<z for z in L) for L in (x,y))
        w,v=moments(q,f),moments(q,g)
        assert w[:2*k-1]==v[:2*k-1]
        r,s=(a-b for a,b in zip(at_k(k,w),at_k(k,v)))
        assert r==0 and s==4*q*val
        if k==5:
            # These two signings agree on all sign-invariant polynomials
            # coming from fewer than nine distinct flipped labels.
            assert invariant(q,f)==invariant(q,g)
        print("k",k,"q",q,"first difference",3*k+1,"value",4*q*val)
        # Independently verify both physical coefficient cases by matchings.
        for r in (2*k-1,2*k):
            u=[1<<i for i in range(r-1)]
            T=tuple(u+[reduce(xor,u)]+([0] if r%2 else []))
            A=fac(2*k-1)*(-1)**(k-1)*fac(k-1)*q
            assert via_paths(q,3*k,T)==A
            assert via_paths(q,3*k+1,T)==(k*(q+1-3*k)+q*(r%2))*A
    print("Direct matching checks of sparse coefficients OK")

if __name__=="__main__":
    count_hubs()
    regular_cases()
    direct_checks()
    sparse_check()
