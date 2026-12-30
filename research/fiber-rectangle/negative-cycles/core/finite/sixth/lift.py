"""Independent ordinary path evaluations, including ternary carries.
Python 3.10+ standard library. Run python -B lift.py without -O.
"""
from math import gcd, comb


def convolution(a,b,mod):
    """Product of polynomials with coefficients in 0..mod-1."""
    if not a or not b:
        return []
    size = len(a)+len(b)-1
    if len(a)*len(b)<128:
        out = [0]*size
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                out[i+j]+=x*y
        return [v%mod for v in out]
    # Every raw convolution coefficient fits into one block of this width.
    width = (min(len(a),len(b))*(mod-1)**2).bit_length()
    width = (width+7)//8

    def pack(z):
        return int.from_bytes(b''.join(x.to_bytes(width,'little') for x in z),'little')
    data = (pack(a)*pack(b)).to_bytes(size*width,'little')
    return [int.from_bytes(data[j:j+width],'little')%mod
            for j in range(0,len(data),width)]


def ordinary(n,mod):
    """Compute W=xF with F=1+x F G, G_i=-(i+2)(2i+1)[x^i]F^2/2."""
    f,g,k = ([0]*n for _ in range(3))
    f[0] = 1
    half=pow(2,-1,mod)

    def solve(l,r):
        if r==l+1:
            # k[l] has terms with both indices strictly less than l.
            k[l]=(k[l]+(2*f[l] if l else 1))%mod
            g[l]=-(l+2)*(2*l+1)*k[l]*half%mod
            return
        m=(l+r)//2
        solve(l,m)
        # Accumulate the products whose larger index lies in [l,m).
        # Only indices < r-l on the other factor can contribute.
        for dest,a,b,shift in ((k,f,f,0),(f,f,g,1)):
            for u,v,end in ((a,b,m),(b,a,l)):
                c=convolution(u[l:m],v[:min(end,r-l)],mod)
                for j in range(m,min(r,l+shift+len(c))):
                    dest[j]=(dest[j]+c[j-l-shift])%mod
        solve(m,r)
    solve(0,n)
    cube = convolution(f,k,mod)[:n]
    b=f
    for _ in range(3):
        b=convolution(f,[(i+1)*v%mod for i,v in enumerate(b)],mod)[:n]
    return b,cube


def paths(n,mod,b,cube):
    """Use the actual denominator of each edge, with no static replacement."""
    c=b[:n]
    weighted=[0]*n

    def solve(l,r):
        if r==l+1:
            i=l+1
            if i<n:
                d=gcd(i*i,n-i)
                weighted[l]=c[l]*(i*i//d)*pow((n-i)//d,-1,mod)%mod
            return
        m=(l+r)//2
        solve(l,m)
        # cube[x]=[z^(x+3)]W^3. c[j] represents the index j+1.
        a=convolution(weighted[l:m],cube[:r-l-1],mod)
        for j in range(m,r):
            c[j]=(c[j]+2*(j+2)*a[j-l-1])%mod
        solve(m,r)
    solve(0,n)
    return c[-1]


def check():
    targets = [(1,6),(2,6),(4,6),(5,7),(7,8),(8,8)]
    limit = max(k*3**a for k,a in targets)
    mod = 3**5
    b,cube = ordinary(limit,mod)
    for k,a in targets:
        n=k*3**a
        q=n//3
        ref=comb(4*k,k)
        v=0
        while ref%3==0:
            v+=1
            ref//=3
        power=3**(v+3)
        assert power<=mod and a>=v+6
        got=paths(n,mod,b,cube)%power
        expected=9*(-1)**(q+1)*comb(4*q,q)%power
        assert got==expected and got%power
        print('k',k,'a',a,'n',n,'carries',v,'modulus',power,'result',got)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check()
