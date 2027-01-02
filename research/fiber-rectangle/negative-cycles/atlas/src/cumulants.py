"""Check the diagrams of the cumulant proofs (§§24.1-7, 26.5-9).
Only standard Python 3.10+ is needed. This is a finite cross-check, not
a verification of any asymptotic statement. Use no -O."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement as multisets, permutations
from functools import lru_cache, reduce
from operator import xor
from math import comb, factorial, prod, perm

if not __debug__:
    raise RuntimeError("Run with assertions")


class Partition:
    def __init__(self,n):
        self.P=list(range(n))

    def root(self,i):
        while self.P[i]!=i:
            self.P[i]=self.P[self.P[i]]
            i=self.P[i]
        return i

    def join(self,i,j):
        self.P[self.root(i)]=self.root(j)

    def size(self):
        return len({self.root(i) for i in self.P})


def compression(C,s):
    # A corner is an exterior vertex or a *whole* nonempty inside run.
    p=next(j for j,v in enumerate(C) if v>=s)
    C=C[p:]+C[:p]
    blocks=[]
    for v in C:
        if v<s and blocks[-1][0]<s:
            blocks[-1].append(v)
        else:
            blocks.append([v])
    return tuple(tuple(b) for b in blocks)


def outer_edges(blocks):
    # Also return the indices of the incident corners in the order of
    # the actual (uncontracted) edge labels.
    for i,A in enumerate(blocks):
        j=(i+1)%len(blocks)
        a=A[-1]
        b=blocks[j][0]
        if a<b:
            yield (a,b),i,j
        else:
            yield (b,a),j,i


def glue(faces,s):
    # Return the connected pairing built by the bridge-free operation
    # and the corner classes of the resulting surface.
    r=len(faces)
    corners=[]
    occ=defaultdict(list)
    for i,blocks in enumerate(faces):
        t=len(corners)
        for e,a,b in outer_edges(blocks):
            occ[e].append((i,t+a,t+b))
        corners.extend(blocks)
    matching=[]
    for e,occ_e in occ.items():
        assert len(occ_e)%2==0 and len({f[0] for f in occ_e})==len(occ_e)
        matching.extend((e,occ_e[i],occ_e[i+1]) for i in range(0,len(occ_e),2))
    last=r+1
    while True:
        P=Partition(r)
        for _,a,b in matching:
            P.join(a[0],b[0])
        assert P.size()<last
        last=P.size()
        if last==1:
            break
        i,j=next((i,j) for i,(e,a,b) in enumerate(matching)
                 for j,(g,c,d) in enumerate(matching) if e==g and P.root(a[0])!=P.root(c[0]))
        e,a,b=matching[i]
        g,c,d=matching[j]
        matching[i]=(e,a,c)
        matching[j]=(e,b,d)
    P=Partition(len(corners))
    for e,a,b in matching:
        P.join(a[1],b[1])
        P.join(a[2],b[2])
    return corners,occ,P


def geometry(faces,s):
    r=len(faces)
    corners,occ,P=glue(faces,s)
    H=len(corners)//2
    assert len(corners)==2*H
    assert H+2>=P.size()+r
    outside=Counter(x[0] for x in corners if x[0]>=s)
    assert min(outside.values())>=2
    v=len(outside)
    b=sum(t>=3 for t in outside.values())
    zeta=sum(max(0,t-3) for t in outside.values())
    delta=H-len(occ)
    B=sum(len(U)//2 for U in occ.values() if len(U)>=4)
    assert zeta+B>=2*delta
    M=H-v+b
    w=M-B
    assert w>=0
    for i,C in enumerate(corners):
        if C[0]>=s and outside[C[0]]==2:
            assert all(P.root(i)==P.root(k) for k,V in enumerate(corners) if C==V)
    if s:
        z=sum(V[0]<s for V in corners)
        h=sum(len(V)-1 for V in corners)
        c=len({P.root(i) for i,V in enumerate(corners) if V[0]<s})
        free={P.root(i) for i,V in enumerate(corners) if V[0]<s}
        free.difference_update(P.root(i) for i,V in enumerate(corners) if len(V)>1)
        c0=len(free)
        assert 0<=c0<=min(c-1,z-r)
        assert z>=r and h>=r and c>=1
        E=H-v-1
        D2=2*(H-v-r)+h
        q=M-b-c+2-r
        assert b+zeta==2*E+2-z
        assert M==3*E+3-z-zeta
        assert q==E+3-c-r and q>=0
        assert D2>=r-2 and 0<=E<=D2
        u=h-r+c-1
        assert 0<=u<=D2+2-r<=D2
        if D2==0:
            assert r==2 and h==z==2 and c==1 and faces[0]==faces[1]
        else:
            exp=(w+q+2*delta if w>=q else 2*q+r)+u
            assert exp<=2*D2+1
            sharp=exp-u+2*(h-r+c0)
            assert sharp<=2*D2+1
    else:
        D=H-v
        assert D>=r-2 and M==3*D-zeta
        if r==2:
            assert D==0 and faces[0]==faces[1]
        else:
            q=M-b+2-r
            assert q==D+2-r and q>=0
            exp2=(2*(w+q+2*delta) if w>=q else 4*q+2*r)+r
            assert exp2<=8*D+2
            if r>=4:
                assert exp2<=8*D
        D2=2*D
    return D2,delta


def partitions(I):
    if not I:
        yield ()
        return
    x=I[0]
    for p in partitions(I[1:]):
        yield ((x,),)+p
        for i in range(len(p)):
            yield p[:i]+((x,)+p[i],)+p[i+1:]


@lru_cache(None)
def partition_terms(r):
    return [(p,(-1)**(len(p)-1)*factorial(len(p)-1)) for p in partitions(tuple(range(r)))]


def joint(masks):
    # Conditional and unconditional signs are treated in exactly the same
    # way here. Only actual random edges are in these masks.
    return sum(weight for P,weight in partition_terms(len(masks))
               if all(not reduce(xor,(masks[i] for i in B)) for B in P))


def valid_sets(masks,order):
    by=defaultdict(list)
    for j,w in enumerate(masks):
        by[w].append(j)
    for prefix in multisets(range(len(masks)),order-1):
        x=reduce(xor,(masks[i] for i in prefix))
        for j in by.get(x,()):
            if j>=prefix[-1]:
                yield prefix+(j,)


def check(n,s,F,maxr):
    inside=set(combinations(range(s),2))
    weights={e:1<<j for j,e in enumerate(e for e in combinations(range(n),2) if e not in inside)}
    paths=[]
    masks=[]
    coeff=[]
    for j in range(3,n+1):
        for S in combinations(range(n),j):
            if S[-1]<s:
                continue
            for rest in permutations(S[1:]):
                if rest[0]>rest[-1]:
                    continue
                C=(S[0],)+rest
                E={tuple(sorted((C[i-1],C[i]))) for i in range(j)}
                if s and len(F&E)%2!=1:
                    continue
                blocks=compression(C,s)
                paths.append(blocks)
                masks.append(sum(weights[e] for e,_,_ in outer_edges(blocks)))
                coeff.append((j-2)*prod((-1)**(a+b*b+1) for a,b in E&inside))
    # Exact moments by sweeping *all* assignments to random edges.
    N=1<<len(weights)
    values=[0]*N
    for m,w in zip(masks,coeff):
        values[m]+=w
    k=1
    while k<N:
        for i in range(0,N,2*k):
            for a in range(i,i+k):
                values[a],values[a+k]=values[a]+values[a+k],values[a]-values[a+k]
        k*=2
    mu=[sum(x**r for x in values)//N for r in range(maxr+1)]
    K=[0]
    assert mu[1]==0
    for r in range(1,maxr+1):
        K.append(mu[r]-sum(comb(r-1,a-1)*K[a]*mu[r-a] for a in range(1,r)))
    stats=[]
    for r in range(2,maxr+1):
        total=diag=num=0
        minD2=None
        repeated=0
        for indices in valid_sets(masks,r):
            U=[masks[i] for i in indices]
            P=Partition(r)
            for i,j in combinations(range(r),2):
                if U[i]&U[j]:
                    P.join(i,j)
            y=joint(U)
            if P.size()>1:
                assert y==0
                continue
            D2,delta=geometry([paths[i] for i in indices],s)
            repeated+=bool(delta)
            num+=1
            minD2=min(minD2,D2) if minD2 is not None else D2
            if r==2 and D2==0:
                diag+=1
            total+=y*prod(coeff[i] for i in indices)*factorial(r)//prod(factorial(c) for c in Counter(indices).values())
        assert total==K[r],(total,K[r],r)
        if r==2 and s:
            assert diag==len(F)*sum(perm(n-s,j-2) for j in range(3,n+1))
        stats.append((r,num,repeated,minD2))
    print("n",n,"T",s,"f",len(F),"signs",N,"faces",len(paths),
          "cumulants",K[2:],"r/count/repeats/min(2D)",stats,flush=True)


if __name__=="__main__":
    check(4,0,set(),6)
    check(5,0,set(),5)
    check(5,2,{(0,1)},5)
    check(5,3,{(0,1),(0,2)},5)
    check(5,4,{(0,1),(2,3)},5)
    check(6,3,{(0,1),(1,2),(0,2)},4)
    check(6,4,{(0,1),(0,2),(2,3)},4)
    print("All moment, pairing, geometry and leading variance tests passed.")
