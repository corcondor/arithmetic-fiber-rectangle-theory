"""Validate the directed switch, the split graph, and explicit signed witnesses."""
from itertools import permutations, product
if not __debug__:raise ValueError('Keep assertions enabled')
def counts(adj,s,t,e,split=False):
    def visit(u,seen,marked):
        if u==t:
            if len(seen)==len(adj):N[int(marked)]+=1
            return
        choices=adj[u]-seen
        if split and u%3!=1 and (mid:=3*(u//3)+1) in choices:choices={mid}
        for v in choices:
            visit(v,seen|{v},marked or {u,v}==e)
    N=[0,0]
    visit(s,{s},False)
    return N
def case(n,X,k=3):
    d=sum(all((i,j) in X for i,j in zip(L,L[1:])) for L in permutations(range(n)))
    a=[n+3*i for i in range(n)]
    b=[i+1 for i in a]
    c=[i+2 for i in a]
    s,t=4*n,4*n+1
    arcs=set(X)|{(s,a[0]),(s,b[0])}
    easy=[s]
    for i in range(n):
        arcs.update([(a[i],c[i]),(c[i],a[i]),(b[i],c[i]),(c[i],b[i]),
                     (b[i],i),(i,t),(a[-1],i)])
        if i+1<n:arcs.update([(a[i],b[i+1]),(i,a[i+1])])
        easy.extend([a[i],c[i],b[i],i])
    easy.append(t)
    V=range(t+1)
    D=[set() for i in V]
    for u,v in arcs:D[u].add(v)
    assert counts(D,s,t,{s,b[0]})==[1,d]
    h=3*len(V)
    H=[set() for i in range(h)]
    def add(u,v):
        H[u].add(v);H[v].add(u)
    for v in V:
        add(3*v,3*v+1);add(3*v+1,3*v+2)
    for u,v in arcs:add(3*u+2,3*v)
    edge={3*s+2,3*b[0]}
    assert counts(H,3*s,3*t+2,edge,True)==[1,d]
    A=list(range(h,h+k));B=list(range(h+k,h+2*k-1))
    N=h+2*k-1
    H.extend(set() for _ in range(2*k-1))
    for u in A:
        for v in range(N):
            if u!=v:add(u,v)
    def expand(p):return [3*v+i for v in p for i in range(3)]
    P=expand(easy)
    Q=expand([s]+easy[3:])
    R=expand(easy[1:3])
    def check(path,negative):
        assert len(set(path))==len(path)>=3
        edges=list(zip(path,path[1:]+path[:1]))
        assert all(v in H[u] for u,v in edges)
        assert any({u,v}==edge for u,v in edges)==negative
    def cycle(blocks):
        return sum(([u]+L for u,L in zip(A,blocks)),[])
    for neg,blocks in [(False,[P]+[[v] for v in B]),(True,[Q,R]+[[v] for v in B[:-1]])]:
        L=cycle(blocks);lengths=set()
        while True:
            check(L,neg);lengths.add(len(L))
            if len(L)==3:break
            # Delete filler vertices and path endpoints first.
            i=next((j for j,v in enumerate(L) if v not in A and
                    (not neg or v not in edge) and (L[j-1] in A or L[(j+1)%len(L)] in A)),None)
            if i is None:i=next(j for j,v in enumerate(L) if v in A)
            assert i is not None
            del L[i]
        assert lengths==set(range(3,N+1-int(neg)))
    assert min(map(len,H))==k
    return d
for n in range(1,4):
    arcs=list(permutations(range(n),2))
    vals=[case(n,{e for e,b in zip(arcs,mask) if b}) for mask in product([0,1],repeat=len(arcs))]
    print(n,'graphs',len(vals),'no',vals.count(0),'yes',len(vals)-vals.count(0),'max d',max(vals))
print('PASS')
