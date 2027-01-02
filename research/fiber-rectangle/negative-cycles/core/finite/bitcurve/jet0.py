"""Zeroth and first jets at m=0 by the polar Green pairing."""
from blockjet import product, mpz, basis, weight
import sys

if not __debug__:
    raise SystemExit('Enable assertions')


def jets0(digits):
    B = digits+digits.bit_length()+6
    q,u,v = basis(B)
    M = len(u)-1
    assert len(v)==M+1 and weight(M-1)<B<=weight(M)
    I = next(n for n in range(M+1) if weight(n)>=digits)
    assert weight(I+1)<B
    mask = (mpz(1)<<B)-1
    # Regular part of Q times the polar vector.
    def regular(p):
        c = product(q, p[::-1], M+1, M+3, mask)
        start = [(-sum(a*b for a,b in zip(c,vec)))&mask for vec in [u,v]]
        a = [0]*(I+2)

        def fill(j):
            if j<2:
                a[j]=start[j]
                return
            t=2*j*(j-1)
            s=(t&-t).bit_length()-1
            assert c[j-2]%(mpz(1)<<s)==0
            mod=mpz(1)<<max(0, B-weight(j))
            a[j]=(-(c[j-2]>>s)*pow(t>>s,-1,mod))%(mod)
            if j<4:
                assert (t*a[j]+c[j-2])%(mpz(1)<<max(0,B-weight(j-2)))==0

        def go(L,R):
            if R==L+1:
                fill(L)
                return
            A=(L+R+1)//2
            go(L,A)
            h=R-L-2
            if h>0:
                k=max(A,L+2)
                z=product(a[L:A],q[:h],k-L-2,R-k,mask)
                for j,r in enumerate(z):
                    c[k+j-2]=(c[k+j-2]+r)&mask
            go(A,R)
        go(0,len(a))
        return a

    f,g=regular(u),regular(v)
    assert f[1]==g[0]
    z=2*f[0]*g[1]-4*f[1]*g[0]
    for n,(s,t) in enumerate(zip(u[:I],v[:I])):
        assert min(B,weight(n))+max(0,B-weight(n+2))>=digits
        z+=(6*n+8)*s*g[n+2]-(6*n+10)*t*f[n+2]
    mask=(mpz(1)<<digits)-1
    return int(g[0]&mask),int(z&mask)


if __name__=='__main__':
    # Supply a different precision to produce a fresh pair on stdout.
    b=int(sys.argv[1]) if len(sys.argv)>1 else 8256
    r,e=jets0(b)
    print(hex(r))
    print(hex(e))
