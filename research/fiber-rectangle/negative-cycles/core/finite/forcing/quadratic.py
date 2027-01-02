"""Quadratic-time check at the smallest prime in the second class.
No external library. Integers a+17*b encode a+b*eta with eta^2=3."""
p=17
assert pow(3,8,17)==16
q=p*p
A=[[((a+b)%p)+p*((a//p+b//p)%p) for a in range(q)] for b in range(q)]
M=[[((a*b+3*(a//p)*(b//p))%p)+p*(((a//p)*b+(b//p)*a)%p) for a in range(q)] for b in range(q)]
neg=M[p-1]
I=[0]+[row.index(1) for row in M[1:]]
def power(a,k):
    b=1
    while k:
        if k&1:b=M[a][b]
        a=M[a][a]
        k//=2
    return b

def values(u,r,v):
    a=[r,v]
    prev=0
    for i in range(p):
        sq=0
        for j in range(i+1):sq=A[sq][M[a[j]][a[i-j]]]
        b=M[2][A[A[a[i]][neg[M[u][sq]]]][neg[prev]]]
        if i<p-2:a.append(M[b][I[(i+1)*(i+2)%p]])
        elif i==p-2:f=b
        prev=sq
    return f,neg[b]


def trim(a):
    while a and not a[-1]:a.pop()
    return a


def ev(f,r):
    t=0
    for x in reversed(f):t=A[M[t][r]][x]
    return t


def interpolate(ys):
    f=[]
    b=[1]
    for i,v in enumerate(ys):
        t=M[A[v][neg[ev(f,i)]]][I[ev(b,i)]]
        f.append(0)
        for j,w in enumerate(b):f[j]=A[f[j]][M[t][w]]
        b=[A[h][neg[M[i][w]]] for h,w in zip([0]+b,b+[0])]
    return trim(f)


def resultant(f,g,padding=None):
    f=f[:]
    g=g[:]
    if not g:return 0
    if padding is not None:assert len(f)==padding+1 and len(g)<=len(f)
    c=power(f[-1],padding+1-len(g)) if padding is not None else 1
    while len(g)>1:
        n,m=len(f)-1,len(g)-1
        while len(f)>m:
            r=M[neg[f[-1]]][I[g[-1]]]
            i=len(f)-m-1
            for j,h in enumerate(g):f[i+j]=A[f[i+j]][M[r][h]]
            trim(f)
        if not f:return 0
        c=M[c][power(g[-1],n+1-len(f))]
        if n*m%2:c=neg[c]
        f,g=g,f
    return M[c][power(g[0],len(f)-1)]


def at(u,r):
    fs=list(zip(*(values(u,r,v) for v in range(7))))
    f,g=[interpolate(y[:6]) for y in fs]
    assert ev(f,6)==fs[0][6] and ev(g,6)==fs[1][6]
    if len(f)<6:return 0
    return resultant(f,g,5)


def fiber(u):
    f=interpolate([at(u,r) for r in range(41)])
    assert ev(f,55)==at(u,55)
    if len(f)!=37:return
    d=trim([M[i%17][x] for i,x in enumerate(f) if i])
    D=M[resultant(f,d)][I[f[-1]]]
    sig=power(D,144)
    assert sig in [0,1,16]
    return D,sig

def support():
    # Symbolic in the time. No prior degree cut is imposed.
    a={(1,0,0):1}
    for ell in range(1,p+2):
        b={}
        def add(t,c):
            if c:b[t]=(b.get(t,0)+c)%p
        for (i,j,k),c in a.items():
            add((i-1,j+1,k),i*c)
            add((i+1,j-1,k),2*j*c)
            add((i+2,j-1,k+1),-2*j*c)
            add((i,j,k-1),k*c)
        a={t:c for t,c in b.items() if c}
        if ell>=p:
            assert max(2*i+3*j for i,j,k in a)<=ell-2
            if ell==p:
                assert any(j==5 for i,j,k in a)


if __name__=="__main__":
    support()
    for u,expected in [(17,(9,1)), (21,(245,16))]:
        v=fiber(u)
        print("p 17, time",u,"discriminant",v[0],"character",1 if v[1]==1 else -1)
        assert v==expected
