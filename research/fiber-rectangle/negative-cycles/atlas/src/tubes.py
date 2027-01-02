"""Checks for collisions with a different N.  Python 3.10 or later.
Finite tests of the exact algebra, not a proof of an asymptotic estimate.
Run from the archive root using python -B src/tubes.py.
"""
from collections import Counter, defaultdict
from itertools import product, permutations, combinations
from math import prod, gcd, isqrt
from argparse import ArgumentParser
from pathlib import Path
from directions_check import profiles, X, Y
from k4 import four, counts
from bipartite import burnside

if not __debug__:
    raise RuntimeError("run without -O")
ROOT=Path(__file__).resolve().parent.parent

def minus(x,y):
    return tuple(a-b for a,b in zip(x,y))

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def norm(x):
    return dot(x,x)

def centered(x):
    return tuple(3*v-sum(x) for v in x)

def pairing(z,w):
    return dot(z[:3],w[3:])-dot(z[3:],w[:3])

def point(t,u,delta):
    x,y=centered(t),centered(u)
    assert sum(t)-sum(u)==delta
    return 24*delta*sum(t)-norm(x)+norm(y), x+y

def check(n):
    table=defaultdict(list)
    rows=0
    for a in profiles(n):
        x,y=tuple(a[i] for i in X),tuple(a[i] for i in Y)
        t,p=four(x)
        u,q=four(y)
        h=sum(x)-sum(y)
        D=sum(t)-sum(u)
        N=norm(centered(minus(t,u)))//6
        e,f,g=minus(minus(t,u),(h,h,h))
        assert 3*(e*f+e*g+f*g)==(D-3*h)**2-N
        table[counts(x,y)].append((t,u,p,q,h,D,N))
        rows+=1
    assert rows==burnside(4,n)[-1]
    same=diff=changed=only=zero=chosen=othersplit=0
    for orbit in table.values():
        if len(orbit)==1:
            continue
        for t,u,p0,q0,h,D,N in orbit:
            has=different=False
            keep=False
            for a,b,x,y,hp,Dp,Np in orbit:
                if p0 in (x,y):
                    keep=True if (a,b,x,y,hp,Dp,Np)!=(t,u,p0,q0,h,D,N) else keep
                if Np==N:
                    same+=1
                    continue
                has=True
                different|=p0 not in (x,y)
                diff+=1
                if abs(sum(t)-sum(b))>abs(sum(t)-sum(a)):
                    a,b,x,y,hp,Dp=b,a,y,x,-hp,-Dp
                    chosen+=1
                delta=sum(t)-sum(a)
                assert delta==sum(b)-sum(u)
                assert p0-x==y-q0
                assert 2*abs(delta)>=abs(D)
                zero+=delta==0
                P,z=point(t,a,delta)
                Q,w=point(b,u,delta)
                value=P-Q+2*pairing(z,w)
                assert value==6*(D*D-Dp*Dp-N+Np)
                assert value==36*(D*h-Dp*hp)-54*(h*h-hp*hp)
                assert abs(value)<=270*n**3
                i,j=D-3*h,Dp-3*hp
                assert (i-j)*(i+j)==N-Np!=0
            changed+=has
            othersplit+=different
            only+=has and not keep
        same-=len(orbit)
    if (ROOT/"results"/"split_norm.txt").exists():
        for line in (ROOT/"results"/"split_norm.txt").read_text().splitlines():
            r=line.split()
            if r and r[0]==str(n):
                assert int(r[1])==rows and int(r[5])==othersplit and int(r[8])==only
    print("columns",n,"classes",rows,"distinct N",changed,"no same split",only,
          "ordered pairs",diff,"same N pairs",same,"swaps",chosen,"delta0",zero,flush=True)

def rank(M):
    M=[list(r) for r in M]
    k=0
    for j in range(len(M[0])):
        v=next((i for i in range(k,len(M)) if M[i][j]),-1)
        if v<0:
            continue
        M[k],M[v]=M[v],M[k]
        for i in range(k+1,len(M)):
            if M[i][j]:
                a,b=M[k][j],M[i][j]
                row=[(a*x-b*y) for x,y in zip(M[i],M[k])]
                g=gcd(*row) or 1
                M[i]=[x//g for x in row]
        k+=1
    return k

def form(h):
    A=[[0]*6 for _ in range(6)]
    for k in (0,3):
        for i in range(3):
            a,b=k+(i+1)%3,k+(i+2)%3
            A[a][b]=A[b][a]=h[k+i]
    return A

def restricted(h):
    # Sign of the second difference is incorporated into h.
    i=next(j for j,v in enumerate(h) if v)
    B=[tuple((q==j)*h[i]-(q==i)*h[j] for q in range(6)) for j in range(6) if i!=j]
    A=form(h)
    U=[[dot(b,x) for x in A] for b in B]
    r=rank([[dot(row,b) for b in B] for row in U])
    assert r+2==rank([a+[x] for a,x in zip(A,h)]+[list(h)+[0]])
    return r

def low(H):
    vals=list(product(range(-H,H+1),repeat=3))
    stat=Counter()
    def special(t):
        L=sorted(map(abs,t))
        return L[0]==0 and 0<L[1]==L[2]
    for x,y in product(vals,repeat=2):
        if not any(x+y):continue
        r=restricted(x+y)
        stat[r]+=1
        if r==0:
            assert (not any(x) and special(y)) or (not any(y) and special(x))
        if r<3 and any(x) and any(y):
            assert special(x) and special(y)
    print("restricted rank",H,*sorted(stat.items()),flush=True)

def qform(a,x):
    return sum(a[i]*x[(i+1)%3]*x[(i+2)%3] for i in range(3))

def near(n,H):
    triples=list(product(range(-n,n+1),repeat=3))
    full=Counter()
    through=Counter()
    direct=Counter()
    for x in triples:
        A,p=norm(x),prod(x)
        for y in triples:
            d=minus(x,y)
            arg=A-norm(y),p-prod(y)
            full[arg]+=1
            if max(map(abs,d))<=H:
                v=plus(x,y)
                cross=(dot(d,v),qform(d,v)+prod(d))
                assert cross==(arg[0],4*arg[1])
                through[cross]+=1
                direct[arg]+=1
    # Reorder the quadruple first by (S,P) and then by nearby endpoints.
    first=sum(v*v for v in through.values())
    assert first==sum(v*v for v in direct.values())
    assert first>=len(triples)**2
    if n<=2:
        cl=defaultdict(list)
        for x in triples:
            for y in triples:
                cl[norm(x)-norm(y),prod(x)-prod(y)].append(x+y)
        assert first==sum(max(map(abs,minus(v,w)))<=H for g in cl.values() for v,w in product(g,repeat=2))
    print("cube",n,H,"energy",sum(v**2 for v in full.values()),"close distinct",
          first-len(triples)**2,"diagonal",len(triples)**2,flush=True)

def incidence():
    # A finite instance of the common-neighbour projection.  Squared
    # distances and all tests of membership are computed over the integers.
    stats=Counter()
    pts=[centered((i,j,0))+centered((k,l,0))
         for i,j,k,l in product(range(-1,2),repeat=4)]
    vals=[(3*c[0]*c[1]+c[4]*c[4]+5*i)%11-5 for i,c in enumerate(pts)]
    for radius in (1,2,3):
        adj=[{j for j,y in enumerate(pts)
              if abs(vals[i]-vals[j]+2*pairing(x,y))<=radius**2}
             for i,x in enumerate(pts)]
        tested=set()
        for i,S in enumerate(adj):
            for o in S:
                Z=pts[o]
                seq=sorted(S,key=lambda j:norm(minus(pts[j],Z)))
                half=len(seq)//2
                for a in seq[half:]:
                    for b in seq[:half]:
                        if a==o or b==o:continue
                        U=minus(pts[a],Z)
                        V=minus(pts[b],Z)
                        G=norm(U)*norm(V)-dot(U,V)**2
                        assert norm(U)>=norm(V)
                        if G<=radius**2*norm(U):
                            continue
                        key=o,a,b
                        if key in tested:continue
                        tested.add(key)
                        S1=adj[o]&adj[a]&adj[b]
                        assert i in S1
                        T=pts[min(S1)]
                        for k in S1:
                            W=minus(pts[k],T)
                            r,s=pairing(W,U),pairing(W,V)
                            assert max(abs(r),abs(s))<=2*radius**2
                            sq=r*r*norm(V)-2*r*s*dot(U,V)+s*s*norm(U)
                            assert 0<=sq<=16*radius**2*G
                            stats["projected"]+=1
                        stats["triples"]+=1
    print("common neighbours",*sorted(stats.items()),flush=True)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--quick",action="store_true")
    quick=ap.parse_args().quick
    for n in ([5,10,12,16] if quick else [5,10,12,14,16,20,23,24,28,30,32,36]):
        check(n)
    for n,H in [(1,1),(2,1),(2,2)]+([] if quick else [(4,2),(5,3)]):
        near(n,H)
    for H in ([1] if quick else [1,2,3]):
        low(H)
    if not quick:
        incidence()
    print("PASS",flush=True)
