"""Least norms, 41-adic lifts, and the order-twelve operator. No floating point."""

# (a,b) represents (a-b*sqrt(-1443))/2.
def norm(u):
    a,b=u
    assert not (a-b)%2
    v,r=divmod(a*a+1443*b*b,4)
    assert not r
    return v

def prod(u,v):
    a,b=u
    x,y=v
    e,r=divmod(a*x-1443*b*y,2)
    f,s=divmod(a*y+b*x,2)
    assert not r and not s
    return e,f

def lift(a,m,c):
    return a+(-((a*a+c)//m)*pow(2*a,-1,41)%41)*m

def direct(n,u):
    m=41**n
    # Lagrange reduction on the inverse image lattice.
    def dot(v,w):return v[0]*w[0]+1443*v[1]*w[1]
    v=(2*m,0)
    w=(u+m*((1-u)%2),1)
    while True:
        if norm(w)<norm(v):
            v,w=w,v
        if 2*abs(dot(v,w))<=dot(v,v):break
        c=(2*dot(v,w)+dot(v,v))//(2*dot(v,v))
        w=(w[0]-c*v[0],w[1]-c*v[1])
    assert abs(v[0]*w[1]-w[0]*v[1])==2*m
    assert (v[0]-u*v[1])%m==0 and (w[0]-u*w[1])%m==0
    assert norm(v)<norm(w)
    return v

seeds=[(2,0),(19,1),(120,2),(1741,1)]
eta=(1438,80)
assert prod(seeds[2],seeds[2])==(3*eta[0],3*eta[1])
assert prod(eta,(19,-1))==(41*1741,41)
assert -1443%8==5 and all(pow(-1443,(p-1)//2,p)==p-1 for p in [5,7])
c=[1,11,3,11]
mult=seeds[0]
u,i=19,9
print('n  cofactor  minimized expression (a,b)  residue of a/b')
for n in range(1,257):
    m=41**n
    k,j=divmod(n,4)
    if not j:mult=prod(mult,eta)
    a,b=prod(mult,seeds[j])
    assert (a-u*b)%m==0 and b%41
    assert norm((a,b))==c[j]*m and norm((a,b))% (41*m)
    assert direct(n,u) in [(a,b),(-a,-b)]
    if n<=8:print(n,c[j],(a,b),u)
    # M=-3i D/u.  The trace of A is 41/8.
    assert (i*i+1)%m==0 and (u*u+1443)%m==0
    w=-3*i*pow(u,-1,m)%m
    assert (481*w*w-3)%m==0 and (16*w-1)%41==0
    assert ((-3*i*16-u)%m==0)==(n==1)
    u=lift(u,m,1443)
    i=lift(i,m,1)
print('independent lattice minima and rotation lift through 41^256 OK')
