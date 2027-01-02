"""Integer checks for the four-point reflection, Sections 37.157 onward."""
from itertools import product, combinations
from functools import reduce
from math import gcd,comb
from collections import Counter,defaultdict
from random import Random
import sys
if not __debug__:
    raise RuntimeError("Do not use -O.")

MATCH=((0,1,2,3),(0,2,1,3),(0,3,1,2))
def sign_matrix(colors,W,inside,flip):
    n=4+len(colors)
    S=[[0]*n for i in range(n)]
    for i,j in combinations(range(n),2):
        if j<4:
            s=inside[(i^j)-1]
        elif i<4:
            k=colors[j-4]
            s=(-1)**((i&k).bit_count()+int(k==0 and flip))
        else:
            s=W[i-4][j-4]
        S[i][j]=S[j][i]=s
    return S

def direct(S):
    # Keep the least vertex first, accumulate both orientations of every cycle.
    n=len(S)
    ans=[0]*8
    for i in range(n-2):
        T={(1<<i,i):1}
        for k in range(2,8):
            U=defaultdict(int)
            for (mask,x),count in T.items():
                for y in range(i+1,n):
                    if not mask>>y&1:
                        U[mask|(1<<y),y]+=count*S[x][y]
            if k>=3:
                ans[k]+=sum(v*S[y][i] for (m,y),v in U.items())
            T=U
    assert not any(x%2 for x in ans)
    return [v//2 for v in ans]

def reflection(colors,W,inside):
    S=sign_matrix(colors,W,inside,False)
    T=sign_matrix(colors,W,inside,True)
    n=len(S)
    Q=[[2*int(i==j)-int(max(i,j)<4) for j in range(n)] for i in range(n)]
    M=[[sum(a*b for a,b in zip(x,y)) for y in S] for x in Q]
    assert [[sum(a*b for a,b in zip(x,y)) for y in Q] for x in M]==[
        [4*x for x in r] for r in T]
    a,b=direct(S),direct(T)
    return [(y-x)//2 for x,y in zip(a,b)]

def terms(colors,W):
    m=len(W)
    val=[[0]*4 for _ in range(4)]
    r=[[0]*4 for _ in range(m)]
    for i,x in enumerate(colors):
        for j,y in enumerate(colors):
            r[i][y]+=W[i][j]
            val[x][y]+=W[i][j]
    Q=sum(val[i][j]*val[k][l] for i,j,k,l in MATCH)
    T=0
    base=0
    L=[]
    for i,x in enumerate(colors):
        p,q,s=(j for j in range(4) if j!=x)
        z=r[i]
        t=-3*z[p]*z[q]*z[s]
        c=0
        for j,k,h in ((p,q,s),(q,s,p),(s,p,q)):
            t+=z[k]*z[h]*val[x][j]
            c+=z[j]*val[k][h]
        T+=t+c*z[x]
        base+=t
        L.append(c)
    pairs=[(i,j) for i,j in combinations(range(m),2) if colors[i]==colors[j]]
    assert T==base+sum((L[i]+L[j])*W[i][j] for i,j in pairs)
    g=reduce(gcd,[val[x][y] for x,y in combinations(range(4),2)],0)
    if g:
        assert all((L[i]+L[j])%(2*g)==0 for i,j in pairs)
        assert (T-base-sum(L[i]+L[j] for i,j in pairs))%(4*g)==0
    size=[colors.count(x) for x in range(4)]
    if sum(x%2 for x in size)<=1:
        assert T%4==0
        par=0
        if m%2:
            odd=next(i for i,v in enumerate(size) if v%2)
            for i,x in enumerate(colors):
                if x!=odd:
                    u,v=(j for j in range(4) if j!=x and j!=odd)
                    par+=r[i][u]//2*(r[i][v]//2)
        assert (T-3*(m%2)*Q)%8==4*(par%2),(size,Q,T,par,val,r)
    return Q,T,g

def independent(colors,W):
    # Direct expansion over four exterior endpoints and one further vertex.
    a=b=0
    n=len(colors)
    for P in product(*[[i for i in range(n) if colors[i]==j] for j in range(4)]):
        for p,q,r,s in MATCH:
            x,y,h,k=(P[t] for t in (p,q,r,s))
            a+=W[x][y]*W[h][k]
            for z in range(n):
                if z not in P:
                    b+=W[x][z]*W[z][y]*W[h][k]+W[x][y]*W[h][z]*W[z][k]
    return a,b

def make(size,data):
    colors=[i for i,n in enumerate(size) for _ in range(n)]
    W=[[0]*len(colors) for _ in colors]
    for (i,j),v in zip(combinations(range(len(colors)),2),data):
        W[i][j]=W[j][i]=v
    return colors,W

def side_conditions():
    r=list(product((-1,1),repeat=4))
    good=Counter()
    for mat in combinations(r,4):
        if any(sum(x*y for x,y in zip(a,b)) for a,b in combinations(mat,2)):
            continue
        for row in r:
            if all(abs(sum(x*y for x,y in zip(h,row)))==2 for h in mat):
                assert all(reduce(lambda x,y:x*y,h+row,1)==-1 for h in mat)
                good[0]+=1
    for x in [1,-1]:
        w=[x,1,1,1]
        for signs in product((1,-1),repeat=6):
            z,W=make((1,1,1,1),signs)
            Q=[[2*int(i==j)-w[i]*w[j] for j in range(4)] for i in range(4)]
            U=[[sum(W[i][k]*Q[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
            is_ok=all(sum(Q[i][k]*U[k][i] for k in range(4))==0 for i in range(4))
            assert is_ok==all(W[i][j]*W[k][l]==x for i,j,k,l in MATCH)
            good[x]+=int(is_ok)
    assert good[1]==good[-1]==8 and good[0]==256
    print('four-row tests',dict(good))

def run(quick):
    rng=Random(6122807)
    side_conditions()
    check=0
    for size in [(1,1,1,1),(2,1,1,1),(3,1,1,1),(2,2,1,1),(2,2,2,1),(2,2,2,2),
                 (1,2,2,3),(1,1,1,5),(0,2,3,1)]:
        n=sum(size)
        h=Counter()
        for _ in range(2 if quick else 14):
            col,W=make(size,(rng.choice([-1,1]) for _ in range(n*n)))
            Q,T,g=terms(col,W)
            assert independent(col,W)==(Q,T)
            ds=reflection(col,W,[rng.choice([-1,1]) for _ in range(3)])
            assert ds==[0]*6+[8*Q,8*T],(size,Q,T,ds)
            h[Q==0,T==0]+=1
            check+=1
    print('full signed cycle DP checks',check,flush=True)
    for size in [(1,1,1,1),(2,1,1,1)]+([] if quick else [(3,1,1,1),(2,2,1,1)]):
        n=sum(size);cnt=Counter()
        for data in product((-1,1),repeat=comb(n,2)):
            col,W=make(size,data)
            Q,T,g=terms(col,W)
            assert independent(col,W)==(Q,T)
            cnt["n"]+=1
            cnt["six"]+=int(Q==0)
            cnt["both"]+=int(Q==T==0)
        print('all exterior signs',size,cnt['n'],cnt['six'],cnt['both'],flush=True)
    for size in [(2,2,2,2),(3,2,2,2),(5,4,4,4),(6,4,4,4),(7,6,6,4)]:
        stats=Counter();n=sum(size)
        for _ in range(20 if quick else 400):
            col,W=make(size,(rng.choice([-1,1]) for _ in range(n*n)))
            Q,T,g=terms(col,W)
            if Q==0:
                stats[g,T%8]+=1
        print('mod8 condition',size,sorted(stats.items()),flush=True)
    print('PASS')

if __name__=='__main__':
    run('--quick' in sys.argv)
