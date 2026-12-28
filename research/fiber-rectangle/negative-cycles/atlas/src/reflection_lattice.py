"""Finite checks of (O.4), (O.11) and the spacings in Theorem 37.6.
The large n claims use proofs. The integers here test the finite identities.
"""
from functools import lru_cache
from itertools import combinations, product
from math import comb, gcd, pi, sqrt
from random import Random
from collections import defaultdict
import sys

if not __debug__:
    raise RuntimeError("Do not use -O.")

cols=range(4)
pairs=tuple(combinations(cols,2))
mat=((0,5),(1,4),(2,3))

def constants():
    # Euler transform is unnecessary; the integral test gives a direct enclosure.
    k=50000
    z=sum(1.0/i**3 for i in range(k,0,-1))
    z3=(z+1/(2*k**2)+z+1/(2*(k+1)**2))/2
    assert abs(z3-1.202056903159594)<1e-13
    Z=pi/(6*z3)
    for odd in (0,1):
        A=B=0
        for x in product(range(2),repeat=4):
            if sum(x)%2!=odd:continue
            par=[x[i]*x[j] for i,j in pairs]
            if sum(par[i]*par[j] for i,j in mat)%2:continue
            # Count primitive directions including the relative weights 3:1
            # for odd vs even multiples in sum d^{-2}.
            v=0
            for r in product(range(2),repeat=3):
                if not any(r) or sum(r[i]*par[5-i] for i in range(3))%2:continue
                for d in (0,1):
                    if all(d*r[i]==par[i] for i in range(3)):v+=2*(1+2*d)
            A+=v
            B+=v*(1+int(not any(x)))
        assert (A,B)==((50,64),(80,80))[odd]
        a,b=A/56*32*Z,B/56*32*Z*32*83/162
        print("n mod 2",odd,"C6=%.10f C7=%.10f C7/C6=%.10f"%(a,b,b/a))

def residue_check():
    count=zero=0
    for m in product(range(4),repeat=4):
        for w in product(*[range(m[i]*m[j]%2,4,2) for i,j in pairs]):
            count+=1
            R=sum(w[i]*w[j] for i,j in mat)
            if R%4:continue
            zero+=1
            s=0
            for v,(i,j) in enumerate(pairs):
                k,l=(t for t in cols if t!=i and t!=j)
                s+=(m[i]+m[j]+6)*m[k]*m[l]*w[v]
            assert s%4==0
    print("all m,w mod 4 respecting parity",count,"R=0 mod 4",zero)
    assert count==4**4*2**6

def check_swaps(quick):
    """Generate compatible integer row multisets. Their common sum is fixed.
    No assumption that they can all be realized is needed for the congruences.
    """
    rand=Random(20261228)
    tested=0
    for mult in range(1,7 if quick else 19):
        for b in product(range(2),repeat=4):
            if mult%2==0 and sum(b)>1 or sum(b)==4:continue
            m=[rand.randrange(2,6)*2+x for x in b]
            rows=[{} for _ in cols]
            w=[[0]*4 for i in cols]
            for i,j in pairs:
                w[i][j]=w[j][i]=mult*(2*rand.randrange(-6,6)+(m[i]*m[j]%2))
                for a,c in ((i,j),(j,i)):
                    h=[2*rand.randrange(-6,6)+m[c]%2 for _ in range(m[a]-1)]
                    h.append(w[a][c]-sum(h))
                    assert h[-1]%2==m[c]%2
                    rows[a][c]=h
            g=gcd(*(w[i][j] for i,j in pairs))
            if not g:continue
            delta=gcd(4*g,24 if sum(b)==0 else 12)
            assert delta==4*(1+int(sum(b)==0))*(1+2*int(g%3==0))
            def value(i):
                def term(row):
                    j,k,l=(t for t in cols if i!=t)
                    a,c,d=(rows[i][t][row] for t in (j,k,l))
                    return w[i][j]*c*d+w[i][k]*d*a+w[i][l]*a*c-3*a*c*d
                return sum(map(term,range(m[i])))
            form=0
            for i,j in pairs:
                k,l=(t for t in cols if t!=i and t!=j)
                form-=(m[i]+m[j]+6)*m[k]*m[l]*w[i][j]
            assert (sum(map(value,cols))-form)%4==0
            for i in cols:
                for j in cols:
                    if j==i:continue
                    z=rows[i][j]
                    a,c=rand.sample(range(m[i]),2)
                    before=value(i)
                    z[a],z[c]=z[c],z[a]
                    assert (before-value(i))%delta==0
                    tested+=1
            # Construct one pair with exactly the generator of the spacing.
            l=next((i for i,v in enumerate(b) if v),3)
            i,j,k=(t for t in cols if t!=l)
            for c in (j,k,l):
                h=rows[i][c]
                x=b[c] if c!=l else (1 if b[l] else 2)
                h[0],h[1]=x+2*int(c!=l),x
                if len(h)>2:h[-1]+=w[i][c]-sum(h)
            before=value(i)
            rows[i][j][0],rows[i][j][1]=rows[i][j][1],rows[i][j][0]
            change=before-value(i)
            assert (change+(24 if not sum(b) else 12))%(4*g)==0
            assert gcd(change,4*g)==delta
    print("integer row swaps",tested)

@lru_cache(None)
def edge(mm):
    return [(j,comb(mm,(mm+j)//2)) for j in range(-mm,mm+1,2)]

@lru_cache(None)
def single(mm,nn,step):
    h=defaultdict(int)
    for x,u in edge(mm):
        if x%step:continue
        for y,v in edge(nn):
            if y%step==0:
                h[x*y]+=u*v
    return dict(h)

def finite(m,step=1):
    x=[m[i]*m[j] for i,j in pairs]
    if sum(x[i]*x[j] for i,j in mat)%2:return 0
    fs=[single(*sorted((x[i],x[j])),step) for i,j in mat]
    assert all(f[t]==f[-t] for f in fs for t in f)
    a,b,c=sorted(fs,key=len)
    # All exact. Symmetry eliminates the negative first coordinate.
    r=0
    for u,k in a.items():
        if u<0:continue
        r+=k*(1+int(u!=0))*sum(v*c.get(u+t,0) for t,v in b.items())
    return r

def table(quick):
    print("b odd_groups n base2_denominator scaled_by_(n/4)^2 fraction_with_3|g")
    for b in ((2,4) if quick else (2,4,6,8,10,12)):
        for s in range(5):
            m=[b+int(i<s) for i in cols]
            n=4+sum(m)
            t=sum(m[i]*m[j] for i,j in pairs)
            r=finite(m)
            u=finite(m,3)
            assert 0<=u<=r<=2**t
            assert (r==0)==(s==4)
            print(b,s,n,t,"%.10f"%(r/2**t*(n/4)**2),"%.10f"%(u/r) if r else "-",
                  flush=True)
    for x,y in [((1,1,1,1),0),((2,1,1,1),320),((3,1,1,1),0),((2,2,1,1),8064)]:
        assert finite(x)*2**sum(comb(t,2) for t in x)==y
    print("PASS")

if __name__=="__main__":
    fast="--quick" in sys.argv
    constants()
    residue_check()
    check_swaps(fast)
    table(fast)
