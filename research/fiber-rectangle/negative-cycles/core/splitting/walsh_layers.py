"""Strong-field coefficient on 13 and 39 spins from excitation paths.
All paths through order h-1 fit in the odd layers of sizes 1,3,...,h-1.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
from math import factorial,prod,comb
from itertools import product,combinations
from collections import Counter
from flint import fmpq_poly as P

if not __debug__: raise RuntimeError("Keep assertions enabled")

def layers(h,p):
    packet=[x for x in product((-1,1),repeat=h) if prod(x)==p]
    cols=packet+[(-1,)*h]
    n=h+len(cols)
    assert n<=39
    def table(i,j):
        if j<i:i,j=j,i
        return -1 if j<h else 1 if i>=h else cols[j-h][i]
    def trans(i,j):
        b=list(range(n))
        b[i],b[j]=j,i
        if j<h:
            for l,c in enumerate(packet):
                b[h+l]=h+packet.index(tuple(c[k] for k in b[:h]))
        assert sorted(b)==list(range(n))
        assert all(table(v,w)==table(b[v],b[w]) for v,w in combinations(range(n),2))
        chunks=[]
        for pos in range(0,39,13):
            z=[0]
            for k in b[pos:pos+13]:
                z+=[x+(1<<k) for x in z]
            chunks.append(z)
        return chunks
    ops=[trans(i,i+1) for i in range(h-1)]
    if p==1:ops.append(trans(h,n-1))
    edges=[((1<<i)|(1<<j),table(i,j)) for i,j in combinations(range(n),2)]
    reps=[]
    ids={}
    for size in range(1,h,2):
        for L in combinations(range(n),size):
            z=sum(1<<i for i in L)
            if z in ids:continue
            r=len(reps)
            reps.append(z)
            ids[z]=r
            q=[z]
            for v in q:
                for a,b,c in ops:
                    w=a[v&8191]|b[(v>>13)&8191]|c[v>>26]
                    if w not in ids:
                        ids[w]=r
                        q.append(w)
                    else:assert ids[w]==r
    assert len(ids)==sum(comb(n,l) for l in range(1,h,2))
    R=[]
    W=Counter(ids.values())
    for v in reps:
        row=Counter()
        for e,s in edges:
            y=v^e
            if y.bit_count()<h:row[ids[y]]+=s
        R.append({j:z for j,z in row.items() if z})
    assert all(R[j][i]*W[j]==w*W[i] for i,r in enumerate(R) for j,w in r.items())
    print("h",h,"packet",p,"states",len(ids),"orbits",len(R),flush=True)
    C={i:sum(cols[r.bit_length()-1-h]) for i,r in enumerate(reps) if r.bit_count()==1 and r>1}
    assert reps[0]==1 and W[0]==h and len(C)==len(set(C.values()))
    return R,[2*(r.bit_count()-1) for r in reps],W,C

def calculation(h):
    N=(1<<(h-1))+1
    L=N+h-1
    t=P([0,1])
    y=L-(t+h-1)*(t+1)
    f=-(t-N+1)*y-h
    def inv(x):
        d,z,_=x.xgcd(f)
        assert d==1 and (x*z)%f==1
        return z%f
    z=P([])
    def series(p):
        R,D,W,C=layers(h,p)
        J=[0,*C]
        B=[z for _ in D]
        B[0]=t+1
        for j in C:B[j]=y+C[j]
        V=[B]
        M=[P([N+h-2]),t]
        ire=inv(t+1)
        detinv=inv((t-N+1)*(2*t+h)-y)
        def mul(v,i):
            return sum((s*v[j] for j,s in R[i].items()),z)
        for k in range(1,h-1):
            v=[z for _ in D]
            for i,d in enumerate(D):
                if d:
                    val=mul(V[-1],i)-sum((M[s]*V[k-s][i] for s in range(1,k+1)),z)
                    v[i]=(val%f)/d
            V.append(v)
            q={j:(mul(v,j)-sum((M[s]*V[k+1-s][j] for s in range(2,k+1)),z))%f for j in J}
            r=sum((W[j]*q[j] for j in C),z)
            s=sum((W[j]*C[j]*q[j] for j in C),z)
            b=(h*L*r+h*s)/(N*h*L-h*h)
            c=(h*r+N*s)/(N*h*L-h*h)
            A=(((t-N+1)*(q[0]+(t+h-1)*c)-b)*detinv)%f
            M.append(A)
            v[0]=A-c
            y0=(q[0]-(t+h-1)*v[0]-(t+1)*A)%f
            for j in C:v[j]=(y0+(q[j]-b-C[j]*c)*ire)%f
        # Check every residual through the last required order.
        for k in range(1,h):
            for i,d in enumerate(D):
                if k==h-1 and d:continue
                val=mul(V[k-1],i)-sum((M[s]*V[k-s][i] for s in range(1,k+1)),z)
                if d:val=val-d*V[k][i]
                assert not (val%f)
        return M
    a=h//2
    Z=h*(t+1)**2+N*y*y-2*h*y+h*L
    factor=2*factorial(h-2)*3**(a-1)*comb(h,2)*2**h
    pred=((factor*(t+1)**2)*inv((t+1)**a*Z)/8**(a-1))%f
    plus,minus=series(1),series(-1)
    assert plus[:-1]==minus[:-1] and plus[-1]-minus[-1]==pred and pred
    if h==4:assert (pred*Z-144)%f==0
    print("Delta odd, first power",h-1)
    print("modulus",f)
    print("coefficient",pred)
    print("prediction from weighted triangles agrees")
if __name__=="__main__":
    for h in [4,6]:calculation(h)
