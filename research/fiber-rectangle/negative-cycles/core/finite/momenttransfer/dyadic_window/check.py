"""Verify the shifted Taylor matrices from samples of R in the unramified quadratic ring."""
from pathlib import Path
from math import comb
def add(x,y):
    return (x[0]+y[0],x[1]+y[1])
def neg(x):
    return (-x[0],-x[1])
def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c-b*d)

# Separate the even-position and odd-position bits of i.
def embed(i):
    a=b=0;r=1
    while i:
        a+=r*(i&1);b+=r*((i>>1)&1)
        r*=2;i//=4
    return (a,b)
def inv_unit(x,M):
    a,b=x
    c=pow(a*a-a*b+b*b,-1,M)
    return (c*(a-b)%M,-b*c%M)

# Lagrange interpolation with the common denominator 2^(128-bits).
def interpolation(n=140):
    bits=min(128-sum((n-1)//(4**r) for r in range(1,5)),(3*n+6)//5)
    M=2**bits
    t=[embed(i) for i in range(n)]
    vals=[]
    for l in Path(__file__).with_name('samples.txt').read_text().splitlines()[:n]:
        i,ah,a,bh,b=map(int,l.split());assert i==len(vals)
        vals.append(((ah<<64)+a,(bh<<64)+b))
    assert len(vals)==n
    c=[(0,0)]*n
    for j in range(n):
        v=(1,0)
        poly=[(1,0)]
        for i in range(n):
            if i==j: continue
            v=mul(v,add(t[j],neg(t[i])))
            poly=[add(x,mul(neg(t[i]),y)) for x,y in zip([(0,0)]+poly,poly+[(0,0)])]
        z=v[0]|v[1]; q=z&-z
        assert q<=2**(128-bits)
        scale=mul(vals[j],inv_unit((v[0]//q,v[1]//q),2**128))
        scale=mul(scale,(2**(128-bits)//q,0))
        for i,u in enumerate(poly):c[i]=add(c[i],mul(u,scale))
    assert all(a%2**(128-bits)==0 and b%2**128==0 for a,b in c)
    coeffs=[(a>>(128-bits))%M for a,b in c]
    assert all(v%2**((3*j+6)//5)==0 for j,v in enumerate(coeffs))
    return M,coeffs
def shift(r,h,M):
    return [sum(v*comb(i,j)*h**(i-j) for i,v in enumerate(r) if i>=j)%M for j in range(len(r))]
def val(x,M):
    return ((x&-x) or M).bit_length()-1
def product(u,v,M,N):
    return [sum(u[j]*v[i-j] for j in range(i+1))%M for i in range(N)]

# Minimal valuation pivots. The Schur complement remains known mod M.
def pivots(rows,M):
    ans=[]
    while rows:
        a,i,j=min((val(x,M),i,j) for i,row in enumerate(rows) for j,x in enumerate(row))
        if 2**a==M:return (False,ans)
        ans.append(a)
        u=rows.pop(i)
        inv=pow(u.pop(j)>>a,-1,M)
        for r in rows:
            c=(r.pop(j)>>a)*inv%M
            for k,x in enumerate(u):r[k]=(r[k]-c*x)%M
    return (True,ans)
def matrix(p,M,d):
    N=(d+1)*(d+2)//2
    p=p+[0]*N
    r=[1]+[0]*(N-1)
    rows=[]
    for j in range(d+1):
        for i in range(d-j+1):rows.append([0]*i+r[:N-i])
        r=product(r,p,M,N)
    return rows

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    M,r=interpolation()
    assert M==2**84
    la=[0,0]+[2*(x+y)%M for x,y in zip(r+[0],[0]+r)]
    print("R(0) mod 2^16", r[0]%65536)
    print("R(-1) mod 2^16",shift(r,-1,M)[0]%65536)
    assert r[0]%65536==33940 and shift(r,-1,M)[0]%65536==36468
    for h in (0,-1):
        p=shift(la,h,M)
        ok,a=pivots(matrix(p,M,11),M)
        assert ok and len(a)==78
        print("center",h,"pivots",*a)
        print("valuation",sum(a),"max",max(a))
        assert (sum(a),max(a))==((2529,79) if h==0 else (2525,74))
