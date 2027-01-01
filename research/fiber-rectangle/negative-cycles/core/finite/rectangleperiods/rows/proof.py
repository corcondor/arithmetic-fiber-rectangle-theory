"""Finite certificate for infinite congruences on the divided power algebra."""
if not __debug__:
    raise RuntimeError("Enable assertions")
TEMPLATES={
1: (7,7,[1,1,7,7,1,1,7,7]),
3: (5,6,[7,4,5,6,3,0,1,2]),
5: (3,3,[5,5,3,3,5,5,3,3]),
7: (1,4,[3,2,1,0,7,6,5,4]),
9: (7,1,[1,3,7,1,1,3,7,1]),
11:(5,2,[7,0,5,2,3,4,1,6]),
13:(3,7,[5,1,3,7,5,1,3,7]),
15:(1,0,[3,6,1,4,7,2,5,0]),
17:(7,5,[1,7,7,5,1,7,7,5]),
}
N=640
ZERO=[0]*N
t=[0,1]+[0]*(N-2)
def binomials():
    row=[1]
    for n in range(N):
        yield [(i,a) for i,a in enumerate(row) if a]
        row=[1]+[(a+b)%16 for a,b in zip(row,row[1:])]+[1]
rows=list(binomials())
def deriv(w):return w[1:]+[0]
def add(a,b):return [(u+v)%16 for u,v in zip(a,b)]
def mul(a,b):
    return [sum(c*a[i]*b[n-i] for i,c in row)%16 for n,row in enumerate(rows)]
def t_mul(g):
    return [0]+[(i*g[i-1])%16 for i in range(1,N)]
for A,(u,v,tail) in TEMPLATES.items():
    d=2*A
    C=A+1
    f=([0,1,u,v]+tail*(N//8))[:N]
    def V(w): return mul(f,deriv(w))
    g=V(f)
    assert all(g[i]%2==1 for i in range(1,N))
    q=2 if d==2 else 6+(d-6)%16
    for _ in range(1,q-1):
        g=V(g)
    eq=[(2*F-2*T-J+C*H)%16 for F,T,J,H in zip(f,t,mul(f,g),t_mul(V(g)))]
    assert not any(eq),(A,q,[(i,x) for i,x in enumerate(eq) if x][:20])
    q=2 if d==2 else 6+(d-6)%8
    H=[f]
    for i in range(q):
        H=[mul(f,add(deriv(g),h)) for g,h in zip(H+[ZERO],[ZERO]+H)]
    for k,g in enumerate(H[1:],1):
        for i,x in enumerate(g):
            if i<=k: assert x%8==0
            else:
                h=i-k
                if h%2: assert x%4==2*int(k<=2)
                elif h%4: assert x%4==0
                else: assert x%8==0, (A,k,i,x)
    print('A =',A,'passed')
