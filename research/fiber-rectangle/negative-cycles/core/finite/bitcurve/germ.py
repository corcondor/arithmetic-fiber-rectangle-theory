"""Compute the two-adic moving residue at zero by a regular local equation.
See germ.md. Only signed integers and odd modular inverses are used.
The optional gmpy2 package changes speed, not output.
"""
try:
    from gmpy2 import mpz as big
except ImportError:
    big = int

if not __debug__:
    raise SystemExit('Assertions are required.')


def inverse_c(bits):
    # v W' in inverse chart, t=v*(v+delta v).
    M=big(1)<<bits
    mask=M-1
    n=(4*bits+2)//3
    a,v,t=[-1],[1],[1]
    w=[-2]
    u=[1]
    for j in range(1,n):
        z=sum(x*y for x,y in zip(w,reversed(v)))&mask
        v.append(z)
        u.append((j+1)*z&mask)
        T=sum(x*y for x,y in zip(u,reversed(v)))&mask
        y=(z-2*T+2*sum(x*y for x,y in zip(t,reversed(a))))&mask
        t.append(T);a.append(y);w.append((j+2)*y&mask)
    def value(x):
        z=dz=0
        for y in reversed(a):
            dz=(z+x*dz)&mask
            z=(y+x*z)&mask
        return (z*x-1)&mask,(dz*x+z)&mask
    x=1
    for j in range(bits.bit_length()+1):
        z,dz=value(x)
        if not z:break
        x=(x-z*pow(dz,-1,M))&mask
    assert value(x)[0]==0
    return x


def qseries(bits):
    b=bits+4
    c=inverse_c(b)
    inv=pow(c,-1,1<<b)
    w,r,V=[c],[inv],[1]
    for j in range(1,bits+3):
        num=sum(x*y for x,y in zip(r,reversed(V)))
        t=(j&-j).bit_length()-1
        assert num%(1<<t)==0
        b-=t
        mask=(big(1)<<b)-1
        y=((num>>t)*pow(j>>t,-1,1<<b))&mask
        w.append(y)
        V.append((r[-1]*pow(2*j-1,-1,1<<b))&mask)
        r.append((-inv*sum(x*y for x,y in zip(r,reversed(w))))&mask)
    mask=(1<<(bits+3))-1
    def mul(v,w):
        return [sum(x*y for x,y in zip(v,reversed(w[:i+1])))&mask
                    for i in range(bits+3)]
    return mul(mul(r,r),r)


def kernel(q,bits):
    M=big(1)<<bits;mask=M-1
    a,b=[0]*bits,[0]*bits
    for n in range(bits-1,0,-1):
        # P_n and P_(n-1) basis, Q_j P_(n+j).
        c,e=1,0
        g,h=0,1
        C,D=q[0],0
        for j in range(1,bits-n):
            if not (c or g or e or h):
                break
            k=n+j
            c,g=(a[k]*c+b[k]*g)&mask,c
            e,h=(a[k]*e+b[k]*h)&mask,e
            C+=q[j]*c
            D+=q[j]*e
        u=pow(C,-1,M)
        a[n]=(-u*D)&mask
        b[n]=(-u*(2*n*(n-1)))&mask
    def rest(p,r):
        z=[p,r]
        for j in range(2,bits):z.append((a[j]*z[j-1]+b[j]*z[j-2])&mask)
        return z
    x,y=rest(1,a[1]),rest(0,u)
    def dot(x,y):return sum(i*j for i,j in zip(x,y))&mask
    f=pow(dot(x,q),-1,M)
    x=[(t*f)&mask for t in x]
    f=dot(y,q)
    y=[(s-f*t)&mask for t,s in zip(x,y)]
    for j,row in enumerate([x,y]):
        for n in range(bits):
            v=dot(row[n:],q)+(2*n*(n-1))*row[n-2]
            assert (v-(n==j))&mask==0
            assert row[n]%(1<<max(n-j,0))==0
    return x,y

def residue(digits):
    # One extra index needed in row 1.
    b=digits+1
    q=qseries(b)
    x,y=kernel(q,b)
    m=(1<<digits)-1
    return int(-sum(t*sum(r*s for r,s in zip(y,q[i+1:])) for i,t in enumerate(x))&m)
