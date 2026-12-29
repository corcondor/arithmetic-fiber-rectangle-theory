"""Integral computation for negative-cycle residue entropy. Python 3.10+, no packages."""
from math import comb
from fractions import Fraction
from functools import lru_cache

def degrees(k):
    q=0
    while q-q.bit_count()<k:
        q+=1
    return q

def nu(a):
    assert a
    return (a & -a).bit_length()-1

class Relation:
    def __init__(self,K):
        self.k=K
        self.d=degrees(K)
        self.m=1<<K
        self.zero=[0]*self.d

    def reduce(self,rows,width,skip=0):
        """Triangular row span mod 2**k. A pivot's annihilator contributes a new row."""
        m=self.m
        rows=[r for r in rows if any(r)]
        pivots=[]; bits=0
        for c in range(width):
            lead=next((r for r in rows if r[c]&1),None)
            if lead is None:
                lead=min((r for r in rows if r[c]),default=None,key=lambda r:r[c]&-r[c])
                if lead is None:
                    continue
            a=lead[c]&-lead[c]
            scale=pow(lead[c]//a,-1,m)
            pivot=[v*scale % m for v in lead]
            pivots.append((c,pivot))
            if c<skip:
                bits+=self.k-nu(a)
            rest=[]
            for r in rows:
                if r is lead:
                    continue
                if r[c]:
                    t=r[c]//a
                    r=[(x-t*y)%m for x,y in zip(r,pivot)]
                if any(r):
                    rest.append(r)
            if a>1:
                r=[v*(m//a)%m for v in pivot]
                if any(r):
                    rest.append(r)
            rows=rest
            if not rows: break
        assert not rows
        return bits,[r[skip:] for c,r in pivots if c>=skip]

    def size(self,rows):
        return self.reduce(rows,self.d,self.d)[0]

    def leaf(self,q):
        d,z=self.d,self.zero
        rows=[]
        for i in range(d):
            a=z.copy(); a[i]=1
            if i: rows.append(a+a)
            if q:
                a[i]=1<<(self.k-q)
                rows.append(a+z)
        return rows

    @lru_cache(None)
    def tr(self,l):
        return [[comb(j,i)*pow(-l,j-i,self.m)%self.m for j in range(i,self.d)] for i in range(self.d)]

    def shift(self,rows,l):
        d=self.d
        def change(a):
            return [sum(x*y for x,y in zip(a[i:],w))%self.m for i,w in enumerate(self.tr(l))]
        return [change(r[:d])+change(r[d:]) for r in rows]

    def join(self,hi,lo,l):
        """Use high half first. Its outgoing state must equal the next input."""
        d,z=self.d,self.zero
        hi=self.shift(hi,l)
        U=self.reduce(hi,2*d,d)[1]
        V=[r[:d] for r in lo]
        gain=self.size(V+U)-self.size(V)
        rows=[r[d:]+r[:d]+z for r in hi]
        rows.extend([(-x)%self.m for x in r[:d]]+z+r[d:] for r in lo)
        return self.reduce(rows,3*d,d)[1],gain

    def gains(self):
        k=self.k
        blocks=[self.leaf(q) for q in range(k+1)]
        out=[]
        for b in range(1,k+1):
            parts=[self.join(u,v,1<<(b-1)) for u,v in zip(blocks[1:],blocks)]
            blocks=[r for r,_ in parts]
            vals={add for _,add in parts}
            assert len(vals)==1
            out.append(vals.pop())
            if self.k>20: print('height',b,'increment',out[-1],flush=True)
        return out


def certificate(n=16):
    from pathlib import Path
    path=Path(__file__).with_name('block_excess.txt')
    rows=path.read_text(encoding='utf8').splitlines()
    k=int(rows[0].split()[1])
    assert rows[0]==f"K {k} D {degrees(k)}"
    assert 1<=n<=k==56 and len(rows)==k+2
    adds=[]
    S=0
    for b,line in enumerate(rows[2:],1):
        m,g,v=map(int,line.split())
        assert m==b and 0<=g<=2*b*b and v==2*S+g
        S=v
        adds.append(g)
    assert Relation(n).gains()==adds[:n]
    print("All offsets agree through height",n)
    lo=Fraction(S,1<<k)
    hi=lo+Fraction(2*(k*k+4*k+6),1<<k)
    assert Fraction(7990157930585,10**13)<lo<=hi<Fraction(7990157930587,10**13)
    print("Excess",S,"denominator",1<<k)
    print("Exact lower",lo,"exact upper",hi)
    print("0.7990157930585 < kappa < 0.7990157930587")
    return adds

if __name__=='__main__':
    import sys
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certificate(int(sys.argv[1]) if len(sys.argv)>1 else 16)
