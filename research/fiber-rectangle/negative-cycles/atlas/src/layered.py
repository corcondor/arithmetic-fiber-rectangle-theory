"""Four path components with two auxiliary label coordinates and one bit.

The test enumerates short cycle patterns, with inclusion-exclusion on their rows.
It works on a power series coefficient, not on a graph with exponentially many
vertices.  The eight label tags are also checked by a direct transform.
"""
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations, permutations, product
from math import prod, comb, factorial as F
from operator import xor
import sys
from theta import profile, multiply, zero
if not __debug__:raise RuntimeError("Keep assertions enabled.")

def lengths(k,j):
    assert (j==2 and k>=5) or (j in (3,4) and k>=4)
    return {2:(1,3,3,2*k-7),3:(1,2,2,2*k-5),4:(2,2,2,2*k-6)}[j]

def N(l):return (3**l+3*(-1)**l)//4

def tag_sums(r):
    # Actual Walsh transforms of the two functions on eight points.
    a=[[int(bool(x&3)==bool(i)) * (-1 if x>>2 and i else 1)
        for x in range(8)] for i in (0,1)]
    u=[[sum(y*(-1)**((x&t).bit_count()) for t,y in enumerate(b)) for x in range(8)] for b in a]
    assert all(m*n==0 for m,n in zip(*u))
    def h(j,t):return u[j//2][t]**r[j]
    ans=sum(h(0,x)*h(1,y)*h(2,z)*h(3,x^y^z) for x,y,z in product(range(8),repeat=3))
    assert ans==2**sum(r)*4**3*N(r[2])*N(r[3])
    return ans

def validate_graph(r):
    d=sum(r)
    sets=[[tuple(t for i,t in enumerate(r) if I>>i&1)
           for I in range(1,16) if I.bit_count()%2==side] for side in (0,1)]
    polys=[]
    for side,blocks in enumerate(sets):
        assert sum(sum(v) for v in blocks)==4*d
        assert sum(sum(v)-len(v)+1 for v in blocks)==4*d-9+side
        p=Counter({(0,()):1})
        for v in blocks:p=multiply(p,profile(v),d)
        polys.append(p)
    polys[0].subtract(polys[1])
    diff={k:v for k,v in polys[0].items() if v}
    assert all(x[0]==d for x in diff)
    expected=Counter({(d,(tuple(sorted(r)),)):1})
    for t in r[1:]:
        u=t+r[0]
        expected[d,tuple(sorted(((u,),(d-u,))))]-=1
    assert {k:c for k,c in diff.items() if zero(k)}==dict(expected)
    # Remove either color. Check that the remaining components are identical.
    for color in (3,12):
        p,q=(Counter(I&color for I in range(16) if I.bit_count()%2==side) for side in (0,1))
        assert p==q
    # In the exceptional case, check the signed counts for every partition
    # of the four paths into occupied components, retaining the path names.
    vals=Counter()
    for side in (0,1):
        for I in product(*[[j for j in range(16) if j.bit_count()%2==side and j>>p&1]
                           for p in range(4)]):
            if all(n%2==0 for n in Counter(I).values()):
                z=tuple(sorted(sum(1<<j for j in range(4) if I[j]==v) for v in set(I)))
                vals[z]+=1-2*side
    assert vals==Counter({(15,):1,(3,12):-1,(5,10):-1,(6,9):-1})

def falling(n,j):
    return prod(range(n-j+1,n+1)) if j<=n else 0

def double(k,L):
    # The two auxiliaries are in the same gap or in two different gaps.
    assert sum(L)==2*k-2 and all(not v%2 for v in L)
    r=[v//2+1 for v in L]
    assert sum(r)==k+2
    y=0
    for same in (True,False):
        R=3 if same else 4
        mult=k if same else comb(k,2)
        for g in product(range(3),repeat=R):
            if g[0]==g[1] or g[-1]==g[-2]:continue
            missing=(3-g[0]-g[1],3-g[-1]-g[-2])
            z=F(k+2-R)*prod(F(v-1) for v in r)
            for i,t in enumerate(r):
                c=missing.count(i)
                z*=falling(L[i]+c,c)
            z//=prod(F(t-g.count(i)) for i,t in enumerate(r))
            y+=mult*z
    return y

def ordered_weight(k,j,r):
    if j==2:
        return k*2*(k-1)*6*F(k-2)
    if j==3:
        a,b,c=r[1:]
        assert a%2==b%2==0 and c%2==1
        return k*F(k-1)*(4+6*(a+b)+6*a*b)
    assert j==4
    return sum(double(k,r[:i]+r[i+1:]) for i,t in enumerate(r) if t==2)

def prediction(k,j,r):
    d=2*k
    w=ordered_weight(k,j,r)
    sign=(-1)**(k+(j==3))
    num=sign*w*prod(F(v) for v in r)*2**d*tag_sums(r)
    assert num%(4*k*8**3)==0
    return num//(4*k*8**3)

@lru_cache(None)
def partitions(n,b):
    # Ordered by first occurrence. A vector of simultaneous row identifications.
    if n==b==0:return (((),1),)
    if not 1<=b<=n:return ()
    result=[]
    for v,h in partitions(n-1,b-1):result.append((v+(1<<(b-1),),h))
    for v,h in partitions(n-1,b):
        for i in range(b):
            t=1<<i
            result.append((v+(t,),-h*v.count(t)))
    return tuple(result)

def compositions(n,k):
    if k==1:yield (n,);return
    for i in range(n+1):
        for v in compositions(n-i,k-1):yield (i,)+v

def patterns(k,extra,l):
    # k ordered pairs of adjacent endpoint columns. Each intervening gap
    # takes at least one row and any internal columns must be isolated.
    for A in compositions(l,k):
        for B in compositions(extra,k+l):
            p=g=0
            end=[]
            aux=[]
            for u in A:
                end.append(p)
                for t in range(u+1):
                    p+=B[g]+1;g+=1
                    if t<u:aux.append((p-1,p))
                end.append(p-1)
            assert p==k+l+extra and len(aux)==l
            yield p,end,aux

def type_of(m):
    # Four column signatures, with their unique dependence of length four.
    a=Counter(m)
    if len(a)!=4 or 0 in a or reduce(xor,a):return ()
    return tuple(sorted(a.values()))

def independent(k,j,r):
    d=sum(r)
    assert d==2*k
    target=tuple(sorted(r))
    def val(m):
        return int(type_of(m)==target)
    weights=Counter()
    # Terms with no interaction of auxiliary columns are products of
    # power sums. A single internal column added on the column side can
    # only multiply an earlier contribution, already zero, by a scalar.
    for l in (1,2):
        for extra in range(j-2*l+1):
            step=2*l+extra
            for p,ends,aux in patterns(k,extra,l):
                for w,mob in partitions(p,3):
                    E=[w[t] for t in ends]
                    masks=[w[a]^w[b] for a,b in aux]
                    # Full label set minus ends and previously assigned auxiliaries.
                    # A free auxiliary has weight 1 for distinct rows.
                    for a in masks:
                        for i in range(d):
                            E[i]^=a
                            weights[step,"one"]-=mob*val(E)
                            E[i]^=a
                    if l==2:
                        for i,t in product(range(d),repeat=2):
                            E[i]^=masks[0]
                            E[t]^=masks[1]
                            weights[step,"two" if t!=i else "both at one"]+=mob*(1+(i==t))*val(E)
                            E[t]^=masks[1]
                            E[i]^=masks[0]
                if l==2:
                    for w,mob in partitions(p,4):
                        # Equality of auxiliary columns imposes one linear row constraint.
                        z=reduce(xor,(w[a]^w[b] for a,b in aux))
                        if z:
                            e=z&-z
                            weights[step,"two equal"]-=mob*val([(v^z if v&e else v)
                                                                    for v in (w[i] for i in ends)])
    # d+2 endpoints: three merged columns are the only possible interaction.
    # Pairs just identify the adjacent rows, leaving power sums.
    for extra in range(j-3+1):
        for p,ends,aux in patterns(k+1,extra,0):
            for w,mob in partitions(p,3):
                cnt=Counter(w[x] for x in ends)
                if len(cnt)!=3:continue
                # The triple must use three different row blocks.
                v=[u-1 for u in cnt.values()]+[1]
                if min(v)>0 and tuple(sorted(v))==target:
                    weights[3+extra,"triple"]+=2*mob*prod(cnt.values())
    nonzero={a:v for a,v in weights.items() if v}
    assert set(nonzero)=={(j,'two' if j==4 else 'one')},nonzero
    n=next(iter(nonzero.values()))*prod(F(v) for v in Counter(r).values())
    assert -n==(-1)**(k+(j==3))*ordered_weight(k,j,r),(k,j,r,n,ordered_weight(k,j,r))
    return n

def main():
    quick="--quick" in sys.argv
    for k in range(4,10 if quick else 17):
        for j in (2,3,4):
            if k==4 and j==2:continue
            r=lengths(k,j)
            if k<=(5 if quick else 10):validate_graph(r)
            num=prediction(k,j,r)
            assert num and (-1)**(k+(j==3))*num>0
            y=independent(k,j,r) if k<=(4 if quick else 6) or (j==2 and k==5) else "-"
            print("length",3*k+j,"paths",r,"dimension",8*k-5,
                  "row test",y,"delta b / q^3",num,flush=True)
    # At 15, use the earlier invariant instead of the placement count.
    r=lengths(4,3)
    assert prediction(4,3,r)==-39*(2*2*2*6)*2**8*tag_sums(r)//8**3
    # At 17, S.18 applies with equal moments through every degree.
    r=lengths(5,2)
    assert prediction(5,2,r)==-3*4**5*F(4)*F(3)**3*tag_sums(r)//8**3
    print("PASS")
if __name__=='__main__':main()
