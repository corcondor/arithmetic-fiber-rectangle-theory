"""A direct test of the two families of two-dimensional examples.

Only Python 3.10+ is needed. The routine direct() takes an ordinary simple
graph, enumerates all its cycles, finds graph automorphisms by backtracking
and takes their orbits on the signs of the fundamental cycles. It has no
information about the intended placement of paths or their permutations.
"""
from collections import Counter
from itertools import combinations, product
from math import comb
if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


class Graph:
    def __init__(self, number):
        self.adj=[set() for _ in range(number)]
        self.edges={}

    def vertex(self):
        self.adj.append(set())
        return len(self.adj)-1

    def path(self, u, v, length):
        assert length>0
        for i in range(length):
            w=v if i==length-1 else self.vertex()
            assert u!=w and u not in self.adj[w]
            self.adj[u].add(w)
            self.adj[w].add(u)
            self.edges[min(u,w),max(u,w)]=len(self.edges)
            u=w

    def edge(self,i,j):
        return self.edges[min(i,j),max(i,j)]

    def check(self,two_connected=True):
        n=len(self.adj)
        color={0:0}
        queue=[0]
        for x in queue:
            for y in self.adj[x]:
                if y not in color:
                    color[y]=1-color[x]
                    queue.append(y)
                assert color[x]!=color[y]
        assert len(queue)==n
        if not two_connected:return
        for deleted in range(n):
            visited={deleted,(deleted+1)%n}
            q=[(deleted+1)%n]
            for x in q:
                for y in self.adj[x]-visited:
                    visited.add(y)
                    q.append(y)
            assert len(visited)==n

    def cycles(self):
        # Only record a cycle when the starting vertex is the smallest,
        # with its first step smaller than its last neighbor.
        result=[]
        for root in range(len(self.adj)):
            def go(x,seen,mask,first):
                for y in self.adj[x]:
                    z=mask^(1<<self.edge(x,y))
                    if y==root and first<x and seen.bit_count()>2:
                        result.append(z)
                    elif y>root and not seen>>y&1:
                        go(y,seen|(1<<y),z,y if x==root else first)
            go(root,1<<root,0,-1)
        assert len(result)==len(set(result))
        return result

    def generators(self):
        """Generate the automorphism group by the point stabilizer chain.
        At each position search for a single map to each possible image.
        Individualize assigned pairs in two copies, refine, backtrack.
        """
        n=len(self.adj)
        def match(x,y):
            if len(set(x))!=len(x) or len(set(y))!=len(y):return
            a,b=[0]*n,[0]*n
            for i,(u,v) in enumerate(zip(x,y),1):
                a[u]=b[v]=i
            while True:
                table={}
                def refine(c):
                    return [table.setdefault((c[u],tuple(sorted(c[v] for v in nb))),len(table))
                            for u,nb in enumerate(self.adj)]
                na,nb=refine(a),refine(b)
                if Counter(na)!=Counter(nb):return
                stable=len(table)==len(set(a))
                a,b=na,nb
                if stable:break
            if len(set(a))==n:
                perm=tuple(b.index(z) for z in a)
                assert all(perm[u]==v for u,v in zip(x,y))
                assert all(perm[u] in self.adj[perm[v]] for u,v in self.edges)
                return perm
            _,z=min((f,z) for z,f in Counter(a).items() if f>1)
            u=a.index(z)
            for v in range(n):
                if b[v]==z:
                    p=match(x+(u,),y+(v,))
                    if p:return p
        fixed=()
        order=sorted(range(n),key=lambda i:-len(self.adj[i]))
        for i,x in enumerate(order):
            for v in order[i+1:]:
                if len(self.adj[x])!=len(self.adj[v]):continue
                if any((u in self.adj[x])!=(u in self.adj[v]) for u in fixed):continue
                p=match(fixed+(x,),fixed+(v,))
                if p:yield p
            fixed+=(x,)

    def direct(self,dimension=2,two_connected=True):
        self.check(two_connected)
        paths={0:0}
        q=[0]
        tree=set()
        for i in q:
            for j in sorted(self.adj[i]):
                if j in paths:continue
                e=self.edge(i,j)
                paths[j]=paths[i]^(1<<e)
                q.append(j)
                tree.add(e)
        chords=[(i,j,e) for (i,j),e in self.edges.items() if e not in tree]
        assert len(chords)==len(self.edges)-len(self.adj)+1
        def mask(s):
            return sum(((s>>e)&1)<<k for k,(_,_,e) in enumerate(chords))
        actions=set()
        for p in self.generators():
            image=[1<<self.edge(p[i],p[j]) for i,j in self.edges]
            def push(s):
                return sum(v for k,v in enumerate(image) if (s>>k)&1)
            rows=tuple(mask(push(paths[i]^paths[j]^(1<<e)))
                       for i,j,e in chords)
            actions.add(rows)
        cycles=self.cycles()
        lengths=sorted(set(k.bit_count() for k in cycles))
        assert len(lengths)==dimension
        parity=[[mask(k) for k in cycles if k.bit_count()==j] for j in lengths]
        def vector(x):
            return tuple(sum((x&s).bit_count()&1 for s in group) for group in parity)
        left=set(range(1<<len(chords)))
        hist=Counter()
        while left:
            x=min(left)
            v=vector(x)
            hist[v]+=1
            left.remove(x)
            todo=[x]
            while todo:
                u=todo.pop()
                assert vector(u)==v
                for f in actions:
                    y=sum(((row&u).bit_count()&1)<<k for k,row in enumerate(f))
                    if y in left:
                        left.remove(y)
                        todo.append(y)
        return lengths,tuple(map(len,parity)),hist


def arms(m,b,A=1,B=2,C=2):
    assert 0<=b<m-b and m>=4 and A!=C
    G=Graph(2)
    for i in range(m):
        u,v=G.vertex(),G.vertex()
        G.path(0,u,A if i>=b else C)
        G.path(v,1,C if i>=b else A)
        for _ in range(2):G.path(u,v,B)
    return G


def arm_formula(m,b):
    a=m-b
    I=(comb(a+2,2)*comb(b+2,2)+(a//2+1)*(b//2+1))//2
    V=(m+2)**2//4
    return I,V


def compare_arms():
    print('Arms m b vertices edges lengths counts I V maximum')
    for m in range(4,8):
        base=None
        for b in range((m+1)//2):
            G=arms(m,b)
            lengths,counts,hist=G.direct()
            assert lengths==[4,10] and counts==(m,4*comb(m,2))
            signature=(len(G.adj),len(G.edges),sorted(map(len,G.adj)),set(hist))
            if base is None:base=signature
            assert signature==base
            assert set(hist)=={(z,m*m-z-k*k) for z in range(m+1)
                               for k in range((m-z)%2,m-z+1,2)}
            I,V=arm_formula(m,b)
            assert (sum(hist.values()),len(hist))==(I,V)
            print(m,b,len(G.adj),len(G.edges),lengths,counts,I,V,max(hist.values()),flush=True)
    for m in [6,9,12,18,24,30,60,120,300,3000]:
        I,V=arm_formula(m,m//3)
        print("formula",m, "same V",V, "mixed I",I,"V/I",V/I)


def ring(r,p,q,d,L=2):
    G=Graph(r)
    mult=[p,q]+[3]*d+[1]*(r-d-2)
    assert len(mult)==r
    for i,k in enumerate(mult):
        for _ in range(k):G.path(i,(i+1)%r,L)
    return G


def ring_formula(p,q,d):
    """Exact set of vector parameters and bounds used in the limit."""
    assert p>q>3 and p%2==q%2==1
    P,Q=(p+1)//2,(q+1)//2
    pairs=P*Q-comb(Q,2)
    count=0
    values=set()
    for j in range(d+1):
        for x in range(1,p+1,2):
            for y in range(1,q+1,2):
                values.add((x*x+y*y+8*j,x*y*3**j))
                count+=1
    assert count==P*Q*(d+1)
    return 2**(d+1)*P*Q,2*len(values),2*(d+1)*pairs,values


def compare_rings():
    print("Rings r p q d lengths counts I V upper")
    for r,p,q,d in [(4,7,5,0),(5,7,5,1),(6,7,5,2),(6,9,5,0)]:
        G=ring(r,p,q,d)
        lengths,counts,hist=G.direct()
        I,V,U,values=ring_formula(p,q,d)
        assert (sum(hist.values()),len(hist))==(I,V)
        assert lengths==[4,2*r]
        expected={((p*p+q*q+8*d-u)//4,(p*q*3**d+sign*v)//2)
                  for u,v in values for sign in (-1,1)}
        assert set(hist)==expected
        print(r,p,q,d,lengths,counts,I,V,U,flush=True)
    print("Common parameters, fixed r and L=2, vertices 3r and edges 4r")
    for r in (32,64,128,256):
        for d in (0,1,2,4,6):
            total=r+2-2*d
            q=2*(total//6)+1
            p=total-q
            I,V,U,_=ring_formula(p,q,d)
            assert p+q+2*d-2==r and I>=U>=V
            print("formula",r,p,q,d,I,V,U,"cross-level loss",U-V)
    # A genuine overlap between different weights, if present, is counted.
    print("PASS")


if __name__=="__main__":
    compare_arms()
    compare_rings()
