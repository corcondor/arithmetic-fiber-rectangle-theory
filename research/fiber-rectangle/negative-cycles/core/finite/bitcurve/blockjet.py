"""Binary residues via block multiplication and backward elimination."""
try:
    from gmpy2 import mpz
except ImportError:
    mpz = int  # Exact fallback. Large regenerations recommended with gmpy2.

if not __debug__:
    raise SystemExit("Enable assertions")


def product(x,y,start,count,mask):
    """Range [start,start+count) of the ordinary convolution, masked."""
    if not x or not y:
        return [0]*count
    if count<28 or min(len(x),len(y)) < 12:
        z=[]
        for j in range(start,start+count):
            a = max(0,j+1-len(y))
            b = min(j+1,len(x))
            z.append(sum(x[i]*y[j-i] for i in range(a,b)) & mask)
        return z
    # Ensure all operands have coefficients in 0..mask.
    width=(2*mask.bit_length()+min(len(x),len(y)).bit_length()+7)//8
    def encode(a):
        return mpz.from_bytes(b''.join((c & mask).to_bytes(width, 'little') for c in a),'little')
    w=encode(x)*encode(y)
    raw=((w>>(8*width*start)) & ((mpz(1)<<(8*width*count))-1)).to_bytes(width*count,'little')
    return [mpz.from_bytes(raw[i:i+width],'little')&mask for i in range(0,len(raw),width)]


def triangular(n,leaf,products,mask):
    """Add shifted convolutions of already-known entries to each future leaf."""
    def go(L,R):
        if R==L+1:
            leaf(L)
            return
        M=(L+R+1)//2
        go(L,M)
        for x,y,z,d in products:
            if L==0:
                v=product(x[:M],y[:M],M-d,R-M,mask)
            else:
                h=R-L-d
                assert 0<=h<=L
                v=product(x[L:M],y[:h],M-L-d,R-M,mask)
                s=product(y[L:M],x[:h],M-L-d,R-M,mask)
                v=[(a+b)&mask for a,b in zip(v,s)]
            for j,c in enumerate(v):
                z[M+j]=(z[M+j]+c)&mask
        go(M,R)
    go(0,n)


def constant(bits):
    mod=mpz(1)<<bits
    mask=mod-1
    N=(4*bits+2)//3
    a,v,t,w,u,z,l,h=([0]*N for _ in range(8))

    def fill(n):
        r=1 if n==0 else z[n]
        v[n]=r
        w[n]=((n+1)*r)&mask
        t[n]=(l[n]+(r+w[n] if n else 1))&mask
        a[n]=(r-2*t[n]+2*h[n])&mask
        u[n]=((n+2)*a[n])&mask

    triangular(N,fill,[(u,v,z,1),(v,w,l,0),(a,t,h,1)],mask)
    x=mpz(1)
    for j in range(bits.bit_length()+1):
        z=dz=0
        for y in reversed(a):
            dz=(z+x*dz)&mask
            z=(y+x*z)&mask
        if (x*z-1)&mask==0:
            return x
        x=(x-((x*z-1)&mask)*pow((dz*x+z)&mask,-1,mod))&mask
    raise AssertionError("Newton lift")


def qsolve(N,bits):
    """W(0) is on the odd branch, and t=1/W."""
    b=bits+4
    mask=(mpz(1)<<b)-1
    t0=pow(constant(b),-1,mask+1)
    t,s,q,V,l=([0]*N for _ in range(5))

    def fill(n):
        nonlocal b
        if n==0:
            t[0]=t0
            s[0]=t0*t0&mask
            q[0]=s[0]*t0&mask
            V[0]=1
            return
        sh=(n&-n).bit_length()-1
        assert l[n]%(1<<sh)==0
        b-=sh
        mod=mpz(1)<<b
        t[n]=(-(l[n]>>sh)*pow(n>>sh,-1,mod)) & (mod-1)
        V[n]=(t[n-1]*pow(2*n-1,-1,mod)) & (mod-1)
        s[n]=(s[n]+2*t0*t[n]) & (mod-1)
        q[n]=(q[n]+s[0]*t[n]+s[n]*t0) & (mod-1)

    triangular(N,fill,[(t,t,s,0),(s,t,q,0),(q,V,l,1)],mask)
    return q


def weight(n):
    return n//2+n-n.bit_count()


def backward(q,bits,M,seed):
    # p_(n-2) computed from p_n,...,p_M. The two leading coefficients
    # are chosen independently before imposing equations n=0,1.
    mask=(mpz(1)<<(bits+weight(M)+4))-1
    p=[0]*(M+1)
    z=[0]*(M+1)
    def fill(j):
        n=M-j
        w=weight(n)
        if j<2:
            p[j]=mpz(j==seed)<<w
        else:
            u=2*(n+2)*(n+1)
            s=(u&-u).bit_length()-1
            assert z[j]%(1<<s)==0 and w+s==weight(n+2)
            mod=mpz(1)<<(bits+w)
            p[j]=(-(z[j]>>s)*pow(u>>s,-1,mod))&(mod-1)
            assert p[j]%(mpz(1)<<w)==0
    # q is known in advance. Handle the two-slot delay at j=1 separately.
    def go(L,R):
        if R==L+1:
            fill(L)
            return
        A=(L+R+1)//2
        go(L,A)
        h=R-L-2
        if h>0:
            k=max(A,L+2)
            v=product(p[L:A],q[:h],k-L-2,R-k,mask)
            for j,c in enumerate(v):
                z[k+j]=(z[k+j]+c)&mask
        go(A,R)
    go(0,len(p))
    low=(mpz(1)<<bits)-1
    return [e&low for e in reversed(p)]


def basis(bits):
    assert bits>=32
    M=next(n for n in range(bits+3) if weight(n)>=bits)
    # Need Q_(i+j+1) to H-(w_i+w_j) bits.
    N=min(bits+4,(2*(bits+2*(M+1).bit_length()+6)+2)//3+3)
    q=qsolve(N,bits)
    x,y=[backward(q,bits,M,s) for s in (0,1)]
    mask=(mpz(1)<<bits)-1
    def row(p):
        v=product(q,p[::-1],0,M+1,mask)[::-1]
        for n in range(2,M+1):
            assert (v[n]+2*n*(n-1)*p[n-2])&mask==0
        for n in (M+1,M+2):
            assert (2*n*(n-1)*p[n-2])&mask == 0
        return v[:2]
    (a,c),(b,d)=row(x),row(y)
    g=pow(a*d-b*c,-1,mask+1)
    u=[(g*(d*e-c*f))&mask for e,f in zip(x,y)]
    v=[(g*(a*f-b*e))&mask for e,f in zip(x,y)]
    assert row(u)==[1,0] and row(v)==[0,1]
    for r in (u,v):
        assert all(not c or (c & -c).bit_length()-1>=weight(j) for j,c in enumerate(r))
    return q,u,v


def residue(bits):
    q,u,v=basis(bits)
    mask=(mpz(1)<<bits)-1
    r=product(u,v,0,len(q)-1,mask)
    return int((-sum(z*l for z,l in zip(r,q[1:])))&mask)
