"""All-positive completion. Check full class counts, the short-support
tables, the exact cycle differences and the first separation at length 17."""
from collections import defaultdict, Counter
from itertools import combinations, permutations, product
from functools import reduce
from math import comb, prod, factorial
from operator import xor
from pathlib import Path
import sys
from walsh15 import invariant, walsh, moments, transform
from rectangles import injections
from matchings import via_paths

if not __debug__: raise RuntimeError("Keep assertions enabled.")
folder=Path(__file__).resolve().parents[1]/'results'
pairs=((0x626e8,0x63ce0),(0x66ee0,0x6aae8))
def data(file):
    return [tuple(map(int,line.split())) for line in (folder/(file+'.txt')).read_text().splitlines()
            if line.strip() and not line.startswith('#')]

def signature(m,f):
    q=1<<m
    w=moments(q,f)
    v=[]
    for k in range(2,5):v.extend([w[2*k]+2*k*w[2*k-1],w[2*k-1]])
    v.append(6*(w[10]+10*w[9])+195*invariant(q,f))
    return tuple(v)

def T(f,exp,q=32):
    w=walsh(q,f)
    a,b,c=[transform(t**i for t in w) for i in exp]
    return sum((1-2*(f>>j&1))*x*y*z for j,(x,y,z) in enumerate(zip(a,b,c)))

def Tslow(f,abc,q=32):
    w=walsh(q,f)
    a,b,c=abc
    return sum(w[x]**a*w[y]**b*w[z]**c*w[x^y^z] for x,y,z in product(range(q),repeat=3))

def normalized(q,f):
    u=sum(i for i in range(1,q) if not i&(i-1) and f>>i&1)
    return f^sum(((i&u).bit_count()%2)<<i for i in range(q))

def bits(x):
    return tuple(i for i in range(1,x.bit_length()) if x>>i&1)

def canonical_small(q,f):
    # In the direct DP f need not be an orbit representative.
    m=q.bit_length()-1
    assert m<=3
    values=[]
    for base in permutations(range(1,q),m):
        perm=[0]
        for j in base:perm+= [u^j for u in perm]
        if len(set(perm))!=q:continue
        values.append(normalized(q,sum((f>>i&1)<<u for i,u in enumerate(perm))))
    return min(values)

def orbit_table():
    X=defaultdict(dict)
    counts=[0,0,2,4,14,176]
    for m,a,f,t in data("phase_orbits"):
        q=1<<m
        assert normalized(q,f)==f and f%2==0 and f<1<<q and f not in X[m]
        idx=[i for i in range(1,q) if i&(i-1)]
        assert f==sum(1<<v for j,v in enumerate(idx) if a>>j&1)
        assert t>0 and prod(q-(1<<j) for j in range(m))%t==0
        X[m][f]=t
    for m in range(2,6):
        q=1<<m
        assert len(X[m])==counts[m] and sum(X[m].values())==1<<(q-m-1)
    assert list(X)==list(range(2,6))
    return X

def check_dual(X):
    dual=data("dual_sets")
    assert len(dual)==176 and sum(u[2] for u in dual)==1<<26
    c=Counter()
    for r,mask,n,a,b in dual:
        assert r==mask.bit_count() and not mask&1 and reduce(xor,bits(mask),0)==0
        c[r]+=n
    for r in range(32):
        v=comb(31,r)+31*sum((-1)**j*comb(16,j)*comb(15,r-j) for j in range(r+1))
        assert v==32*c[r]
    old=Counter((r,n) for r,mask,n,u in data('orbits'))
    aa=Counter((r,n) for r,x,n,u,v in dual if 3<=r<=10)
    assert aa==old
    V=list(X[5])
    def ch(d):
        return tuple(d[V.index(f)]-d[V.index(g)] for f,g in pairs)
    seen=Counter((r,n,*ch(d)) for m,r,mask,n,*d in data('short_orbits') if m==5)
    assert seen==Counter((r,n,u,v) for r,x,n,u,v in dual if 3<=r<=10)
    print('Dual',len(dual),'orbits. Weight 3..10',sum(aa.values()),'orbits and',sum(c[r] for r in range(3,11)),'sets. Both traversals agree.')

def closed_sums(q,modes):
    out={f:[0]*(min(17,2*q+1)-2) for f in modes}
    freq={f:[] for f in modes}
    short=data("short_orbits")
    coeff=data("phase_coeff")
    assert len(short)==len(coeff)==38
    for (m,r,mask,n,*counts),(dim,r2,u,*weights) in zip(short,coeff):
        assert (m,r,mask)==(dim,r2,u)
        if 1<<m!=q:continue
        assert r==mask.bit_count() and not mask&1 and reduce(xor,bits(mask))==0
        assert len(counts)==len(modes) and len(weights)==len(out[0])
        assert all(0<=a<=n for a in counts) and not counts[0]
        for f,count in zip(modes,counts):
            for i,w in enumerate(weights):out[f][i]+=count*w
            if r<=8:freq[f].append(count)
    return out,freq

def low_matrices(m,X,out):
    q=1<<m
    if m<=3:
        records=0
        for size,f,*z in data("walsh_direct"):
            if size!=q:continue
            assert out[canonical_small(q,f)][:len(z)]==z
            records+=1
        assert records==(8 if q==4 else 128)
    if m==4:
        z=out[0]
        assert len(z)==15
    sig={f:signature(m,f) for f in X}
    for f,g in combinations(X,2):
        for h,j in enumerate([6,7,9,10,12,13,15],1):
            if j>2*q+1:break
            assert (out[f][:j-2]==out[g][:j-2])==(sig[f][:h]==sig[g][:h])
    if m==5:
        f,g=(normalized(q,t) for t in (0x33acff94,0x655bcbba))
        # The two normalized functions need not be our chosen GL representatives.
        def find(x):
            a=[v for v in X if signature(5,v)==signature(5,x)]
            assert len(a)==1
            return a[0]
        a,b=map(find,(f,g))
        assert out[a][:12]==out[b][:12] and out[a][12]-out[b][12]==-39258685440

def rectangle(w,k):
    """Unordered affine planes in the space of row labels."""
    q=len(w)
    z=0
    for a,b,c in combinations(range(q),3):
        d=a^b^c
        if d<c:continue
        I=(a,b,c,d)
        g=prod(w[i] for i in I)
        poly=[1]+[0]*(k-2)
        for i,t in enumerate(w):
            if i not in I:
                for j in range(k-2,0,-1):poly[j]+=poly[j-1]*t*t
        z+=g*(4*poly[k-2]+sum(w[i]**2 for i in I)*poly[k-3])
    return 6*factorial(k-2)*z

def check17(X,out,freq,quick):
    V=list(X)
    g=Counter(tuple(y[:14]) for y in out.values())
    assert len(g)==174 and set((f,h) for f,h in combinations(V,2)
           if out[f][:14]==out[h][:14])==set(pairs)
    nearest=sorted((abs(out[a][14]-out[b][14]),a,b) for a,b in combinations(V,2))
    assert [(v,a,b) for v,(a,b) in zip([2087354105856,6262062317568],pairs)]==nearest[:2]
    for i,(a,b) in enumerate(pairs):
        diff=out[a][14]-out[b][14]
        assert freq[a]==freq[b]
        assert sorted(walsh(32,a))==sorted(walsh(32,b))
        dif=[]
        for abc in [(2,2,2),(2,2,3),(2,3,3),(3,3,3)]:
            v=T(a,abc)-T(b,abc)
            assert v==Tslow(a,abc)-Tslow(b,abc)
            dif.append(v)
        assert dif[:2]==[0,0] and -12*(9*dif[2]+dif[3])==diff
        wh=[[u+1 for u in walsh(32,f)] for f in (a,b)]
        assert diff==2*(rectangle(wh[0],5)-rectangle(wh[1],5))
        print('Pair',hex(a),hex(b),'sizes',X[a],X[b],'T222 T223 T233 T333',*dif,'b17',diff)
        for h in [1,2,4]:
            a1,b1=(f*sum(1<<(32*t) for t in range(h)) for f in (a,b))
            side=-12*(9*h**9*dif[2]+h**10*dif[3])
            assert side==-12*(9*(T(a1,(2,3,3),32*h)-T(b1,(2,3,3),32*h))+
                                 T(a1,(3,3,3),32*h)-T(b1,(3,3,3),32*h))
            print('Lift',32*h,'b17 difference',side)
    if quick:return
    # Independent matching enumeration, with no auxiliary column eliminated.
    val=[[0]*3 for _ in pairs]
    for r,mask,n,x,y in data('dual_sets'):
        if r>10 or not(x or y):continue
        assert r in (9,10)
        t=bits(mask)
        S=t+(0,) if r==9 else t
        coeff=[via_paths(32,j,S)*(2 if r==9 else 1) for j in range(15,18)]
        print(r,mask,n,x,y,'coefficients',*coeff)
        for a,c in enumerate([x,y]):
            for z,t in enumerate(coeff):val[a][z]+=t*c
        injections.cache_clear()
    assert val==[[0,0,2087354105856],[0,0,-6262062317568]]
    print('Other matching enumeration',val)

def main():
    X=orbit_table()
    check_dual(X)
    for m,v in X.items():
        expected={2:(6,2),3:(6,4),4:(7,14),5:(17,176)}[m]
        out,freq=closed_sums(1<<m,v)
        low_matrices(m,v,out)
        print('m',m,'representatives',len(v),'normalized signings',sum(v.values()))
        print('length, single count, prefix count, largest block, paired collisions')
        first=[]
        for i in range(len(out[0])):
            single=Counter(u[i] for u in out.values())
            prefix=Counter(tuple(u[:i+1]) for u in out.values())
            assert len(single)==len(prefix)
            if len(single)==len(out):first.append(i+3)
            print(i+3,len(single),len(prefix),max(prefix.values()),sum(comb(z,2) for z in prefix.values()))
        assert (min(first),len(out))==expected
        if m==5:check17(v,out,freq,"--quick" in sys.argv)
    print("PASS")

if __name__=="__main__":main()
