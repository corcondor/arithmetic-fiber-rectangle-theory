"""Local transverse-field Ising coefficients on signed graphs. Python 3.10+.
All checks use integer recurrences or exact rational arithmetic.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, permutations
from math import comb, factorial, lcm
from pathlib import Path
import json


def square_free(edges):
    """Coefficients for using each coupling once, with unit positive signs."""
    flips = [1 << a | 1 << b for a,b in edges]
    n = 1 << len(flips)
    boundary=[0]*n
    psi=[Q(0)]*n
    E=[Q(0)]*n
    psi[0]=Q(1)
    for mask in range(1,n):
        bit=mask & -mask
        boundary[mask] = boundary[mask ^ bit] ^ flips[bit.bit_length()-1]
        num=sum(psi[mask ^ (1 << i)] for i in range(len(edges)) if (mask >> i)&1)
        if not boundary[mask]:
            E[mask]=-num
        else:
            sub=(mask-1)&mask
            while sub:
                if E[sub]: num+=E[sub]*psi[mask^sub]
                sub=(sub-1)&mask
            psi[mask]=num/boundary[mask].bit_count()
    return E[-1]


def ring(n,v=0):
    return [(i+v,(i+1)%n+v) for i in range(n)]


def bouquet(a,b):
    return ring(a)+[(0 if i==0 else a+i-1,0 if i==b-1 else a+i) for i in range(b)]


def coeff(es):
    d=1
    for k in Counter(tuple(sorted(e)) for e in es).values():d*=factorial(k)
    return square_free(es)/d


def ij(u,v):
    return (1 << u) | (1 << v)


def clique(n, negative=()):
    s = {ij(i,j):1 for i,j in combinations(range(n),2)}
    for i,j in negative:
        s[ij(i,j)]=-1
    return s


def kappa(j):
    return Q(comb(2*j-2,j-1), 2**(j-1))


def energy(n, edge, order, local=False, occupations=False):
    """Solve the spin-basis eigenvector equation with vacuum amplitude 1.

    Scale all order-k amplitudes by L**k and energies by L**(k-1).
    Keep just states from which the vacuum remains reachable within order.
    """
    L = lcm(*range(2,n+1,2))
    psi=[{0:1}]
    E=[0]
    for j in range(1,order+1):
        prev=psi[-1]
        E.append(-sum(v*prev.get(e,0) for e,v in edge.items()))
        if j==order:
            break
        cap=2*min(j,order-j)
        new=defaultdict(int)
        # Reverse the traversal for the descending layers.
        if j*2>order:
            for h in range(2,cap+1,2):
                for S in combinations(range(n),h):
                    u=sum(1 << i for i in S)
                    new[u]=sum(v*prev.get(u^e,0) for e,v in edge.items())
        else:
            for u,a in prev.items():
                if not a:
                    continue
                for e,v in edge.items():
                    w=e^u
                    if w:
                        new[w]+=v*a
        for t in range(2,j):
            if E[t]:
                for u,a in psi[j-t].items():
                    if u and u.bit_count()<=cap:
                        new[u]+=E[t]*a
        psi.append({u:(L//u.bit_count())*z for u,z in new.items() if z})
    out=[Q(E[j], L**(j-1)) if j else Q(0) for j in range(order+1)]
    if occupations:
        # Compute <N_v> from squared amplitudes, independently of
        # the proof by differentiation. The numerator starts at order 2.
        occ=[[Q(0)]*(order+1) for _ in range(n)]
        norm=[1]+[0]*order
        for j in range(2,order+1):
            for t in range(1,j):
                for u,z in psi[t].items():
                    q=z*psi[j-t].get(u,0)
                    if not q:
                        continue
                    norm[j]+=q
                    while u:
                        bit=u&-u
                        occ[bit.bit_length()-1][j]+=q
                        u^=bit
            for row in occ:
                row[j]-=sum(norm[i]*row[j-i] for i in range(2,j))
        # Direct off-diagonal expectations of sigma_e X_u X_v.
        bonds={}
        for e,sign in edge.items():
            z=[0]*order
            for j in range(1,order):
                z[j]=sign*sum(a*psi[j-t].get(u^e,0)
                              for t in range(j+1) for u,a in psi[t].items())
                z[j]-=sum(norm[t]*z[j-t] for t in range(2,j))
            bonds[e]=[Q(a,L**j) for j,a in enumerate(z)]
        return out,[[Q(z,L**j) for j,z in enumerate(row)] for row in occ],bonds
    if not local:
        return out
    assert order>=3
    # At degree 3, normalization does not yet affect the excited-site probability.
    p3=[Q(2*sum(a*psi[2].get(u,0) for u,a in psi[1].items() if u >> i & 1),L**3)
        for i in range(n)]
    return out,p3


def tree_pair():
    return [[(0,8),(0,1),(1,2),(1,5),(2,3),(2,4),(5,6),(5,7),(8,9),(8,11),(9,10)],
            [(0,6),(0,10),(0,1),(1,2),(1,5),(2,3),(2,4),(6,7),(7,8),(7,9),(10,11)]]


def small_pair():
    return [[(0,4),(1,4),(0,5),(2,5),(1,6),(2,6),(k,6)] for k in (3,4)]


def incidence(n, edge):
    val=[0]*n
    neg=[0]*n
    for a,b,c in combinations(range(n),3):
        q=edge.get(ij(a,b),0)*edge.get(ij(a,c),0)*edge.get(ij(b,c),0)
        for v in (a,b,c):
            val[v]+=q
            neg[v]+=(q<0)
    return val,neg


def known_pairs():
    for n,pair in [(8,small_pair()),(12,tree_pair())]:
        energies=[]
        for es in pair:
            edge=clique(n,es)
            E,p3=energy(n,edge,12,True)
            signed,t=incidence(n,edge)
            assert p3==signed
            energies.append(E)
            print('K',n,'t =',sorted(t),'T =',sum(x*x for x in t))
            print('  site order 3 =',sorted(map(int,p3)))
            print('  ground orders 2..12 =',' '.join(map(str,E[2:])))
        diff=[b-a for a,b in zip(*energies)]
        assert next(i for i,v in enumerate(diff) if v)==(6 if n==8 else 8)
        assert diff[6 if n==8 else 8]==(-84 if n==8 else -288)
        print('  B-A orders 2..12 =',' '.join(str(b-a) for a,b in zip(*[e[2:] for e in energies])))


def check_clusters():
    for j in range(3,11):
        assert coeff(ring(j))==-kappa(j)
    print("Simple cycles 3..10 match the central binomial coefficients.")
    types=[("sixfold edge",[(0,1)]*6,-1,16),
           ("adjacent 4,2",[(0,1)]*4+[(1,2)]*2,3,16),
           ("doubled star",[(0,1),(0,2),(0,3)]*2,-3,16),
           ("doubled path",[(0,1),(1,2),(2,3)]*2,-7,16),
           ("doubled triangle",ring(3)*2,21,8),
           ("square and repeated side",ring(4)+[(0,1)]*2,7,8),
           ("square and doubled diagonal",ring(4)+[(0,2)]*2,7,4),
           ("square and doubled leaf",ring(4)+[(0,4)]*2,-9,4),
           ("triangle pair sharing a vertex",bouquet(3,3),-21,4),
           ("3,5 at a vertex",bouquet(3,5),-85,4),
           ("4,4 at a vertex",bouquet(4,4),-179,8)]
    for name,edges,a,b in types:
        c=coeff(edges)
        print(name,c)
        assert c==Q(a,b)
    for a,b in [(3,3),(3,4),(3,5),(4,4)]:
        assert not coeff(ring(a)+ring(b,a))


@cache
def cycle_sets(n,j):
    masks=[]
    for a,*other in combinations(range(n),j):
        for tail in permutations(other):
            if tail[0]<tail[-1]:
                seq=(a,)+tail+(a,)
                masks.append(tuple(ij(i,k) for i,k in zip(seq,seq[1:])))
    return masks


def cycle_sum(n,edge,j):
    s=0
    for cycle in cycle_sets(n,j):
        z=1
        for e in cycle:
            z*=edge.get(e,0)
        s+=z
    return s


def sixth(n,edge):
    u,_=incidence(n,edge)
    S4=cycle_sum(n,edge,4)
    S6=cycle_sum(n,edge,6)
    B=Q(sum(t*t for t in u)-3*comb(n,3)-8*S4,2)
    K=-Q(comb(n,2),16)+Q(15,4)*comb(n,3)-6*comb(n,4)
    return K+(43-9*n)*S4-Q(63,8)*S6-Q(21,4)*B


def cliques():
    count=0
    for n in range(2,7):
        rest=[ij(i,j) for i,j in combinations(range(1,n),2)]
        for x in range(1<<len(rest)):
            edge=clique(n)
            for i,e in enumerate(rest):
                if x>>i&1:
                    edge[e]=-1
            e,p=energy(n,edge,6,True)
            val,_=incidence(n,edge)
            assert val==p and e[3]==-Q(sum(val),2)
            assert e[6]==sixth(n,edge)
            count+=1
    print("rooted switching classes of cliques n=2..6",count)
    assert count==1099


def induce(S,edge):
    return {ij(a,b): edge[ij(u,v)] for (a,u),(b,v) in
            combinations(enumerate(S),2) if ij(u,v) in edge}


def diluted(n,edge):
    # Top power of site retention at each order, from all induced subsystems.
    top=[Q(0)]*(n+1)
    rooted=[[Q(0)]*n for _ in range(n+1)]
    tagged=[{e:Q(0) for e in edge} for _ in range(n+1)]
    for r in range(2,n+1):
        for S in combinations(range(n),r):
            E,occ,bonds=energy(r,induce(S,edge),n,occupations=True)
            original={ij(u,v):ij(S[u],S[v]) for u,v in combinations(range(r),2)}
            for j in range(max(r,3),n+1):
                factor=(-1)**(j-r)*comb(n-r,j-r)
                top[j]+=factor*E[j]
                for t,v in enumerate(S):
                    rooted[j][v]+=factor*occ[t][j]
                for e,a in bonds.items():
                    tagged[j][original[e]]+=factor*a[j-1]
    for j in range(3,n+1):
        s=[0]*n
        se={e:0 for e in edge}
        for c in cycle_sets(n,j):
            z=1
            support=0
            for e in c:
                support|=e
                z*=edge.get(e,0)
            for v in range(n):
                if support>>v&1:
                    s[v]+=z
            if z:
                for e in c:
                    se[e]+=z
        assert tagged[j]=={e:kappa(j)*z for e,z in se.items()}
        assert rooted[j]==[Q(j-1,j)*kappa(j)*z for z in s]
    return [-top[j]/kappa(j) for j in range(3,n+1)]


def examples():
    with (Path(__file__).resolve().parents[1]/"hamilton"/"examples.json").open(
            encoding="utf-8") as f:
        data=json.load(f)
    counts=[0,0]
    checks=bond_checks=0
    for i,g in enumerate(data,1):
        n=g['n']
        edge={ij(*map(int,e)):1-2*(e in g['neg']) for e in g['edges']}
        plain={e:1 for e in edge}
        S,N=diluted(n,edge),diluted(n,plain)
        checks+=2*n*(n-2)
        bond_checks+=2*len(edge)*(n-2)
        b=[(a-z)/2 for a,z in zip(N,S)]
        for j in range(3,n+1):
            assert S[j-3]==cycle_sum(n,edge,j)
            assert N[j-3]==cycle_sum(n,plain,j)
            assert b[j-3].denominator==1
            counts[N[j-3]>0]+=1
        assert (N[-1],b[-1])==(g["h"],g["b"])
        print("example",i,"b_3..b_n",list(map(int,b)),"Hamilton signed sum",S[-1])
    print("lengths absent/present",counts,"rooted coefficients checked",checks)
    print("bond coefficients checked",bond_checks)
    assert counts==[15,49] and checks==880


def rectangles(q):
    n=2*q+1
    all_edges=clique(n)
    coords=[S for S in combinations(range(q),4) if S[0]^S[1]^S[2]^S[3]==0]
    for z in range(0,1<<q,2):
        edge=all_edges.copy()
        for u in range(q):
            for j in range(q+1):
                v=j%q
                edge[ij(u,q+j)]=(-1)**((u&v).bit_count()+((z>>v)&1))
        D=sum(1+(0 in S) for S in coords if sum((z>>x)&1 for x in S)%2)
        E,p3=energy(n,edge,6,True)
        val,neg=incidence(n,edge)
        assert p3==val
        T=sum(t*t for t in neg)
        if z==0:
            ref,H=E,T
        assert E[:6]==ref[:6]
        assert T-H==-3*q*D and E[6]-ref[6]==-63*q*D
        if q==4 and z==2:
            print("q=4, swap at 1: delta T",T-H,"delta energy at 6",E[6]-ref[6])
    print("rectangles q",q,"sign patterns",1<<(q-1))


if __name__=="__main__":
    assert __debug__
    check_clusters()
    known_pairs()
    cliques()
    examples()
    for q in (4,8):
        rectangles(q)
    print("PASS")
