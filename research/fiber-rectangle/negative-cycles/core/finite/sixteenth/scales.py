"""Initial polynomials over F_41, certificates for scales.md."""
from math import gcd, factorial
from norms import norm_index, direct
from lift16 import p, shift, red, digit, div, mul, derivative, gcd as pgcd, jet, kernel

def v(a):
    assert a
    h=0
    while a%p==0:
        h+=1
        a//=p
    return h

def monic(f):
    return red([x*pow(f[-1],-1,p) for x in f])

def pair_test(m,s):
    """Reduce the one/two-column blocks directly, up to a unit."""
    def column(j):
        nonlocal w
        if j>=m:return (1,0)
        a,b=m-j,2*(j+1)*j*j
        i,k=v(a),v(b)
        n=s+i-k
        w+=min(0,n)
        c=(a//p**i)*pow(b//p**k,-1,p)%p
        return (int(n>=0),c*int(n<=0))
    w=v(8**(m-1)*factorial(m-1)**2*factorial(m+1)//2)
    P=[1]
    for l in range(p,m+1,p):
        a,u=column(l-1)
        b,z=column(l)
        P=red(mul(P,[a*b,-3*(a*z+b*u),33*u*z]))
    return w,monic(P)

def main():
    assert all(pow(x,20,p)==40 for x in [481,193,3])
    L,*_=direct(42)
    for m in [1,3,4,9,19,27,39]:
        f=red(L[m])
        assert len(f)==m and pgcd(f,derivative(f))==[1]
    assert norm_index(digit(L[40],p),p)==1
    print('squarefree with full degree: 1 3 4 9 19 27 39')
    print('index at m=40 after division by p:',norm_index(digit(L[40],p),p))
    print('z degree linear-root-multiplicities (root:order) gcd')
    for z in range(1,p):
        P=[2*z,-3]
        for b in range(1,z):
            P=red(mul(P,[4*b**3,-6*z*b,33*(z-b)]))
        assert monic(P)==pair_test(z*p,1)[1]
        assert len(P)==2*z
        g=len(P)-1
        roots=[]
        for a in range(1,p):
            f=P
            n=0
            while f:
                f,r=div(f,[-a,1])
                if r:break
                n+=1
            if n:roots.append(f'{a}:{n}')
            g=gcd(g,n)
        assert g==1
        print(z,len(P)-1,*roots,g)
    # Independent scaled reversed coefficients for all low rows and examples.
    ids=list(range(40,124))+[163,164,165,167,173,191,203,204,205,206,247,249,255,273,285]
    K,B=kernel(max(ids))
    for m in ids:
        for s in (1,2):
            w,P=pair_test(m,s)
            f=jet(m,w+1,K,B)
            actual=monic(digit([a*p**(s*i) for i,a in enumerate(f)],p**w))
            assert P==actual
    print('compared with scaled recurrence:',2*len(ids),'initial polynomials up to m',max(ids))

if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    main()
