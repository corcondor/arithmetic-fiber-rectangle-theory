"""Integer resultant certificate excluding a two-node defect of symmetry."""
from math import comb,gcd
def sub(u,v):
    assert len(u)==len(v)
    return [a-b for a,b in zip(u,v)]
def mul(u,v):
    out=[0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        for j,y in enumerate(v):out[i+j]+=x*y
    return out
def resultant(a,b):
    m,n=len(a)-1,len(b)-1
    assert a[-1]*b[-1]!=0
    mat=[[0]*i+a+[0]*(n-i-1) for i in range(n)]
    mat.extend([[0]*i+b+[0]*(m-i-1) for i in range(m)])
    d=1
    while len(mat)>1:
        p=mat[0][0]
        assert p
        B=[]
        for row in mat[1:]:
            L=[]
            for u,v in zip(row[1:],mat[0][1:]):
                x,r=divmod(p*u-row[0]*v,d)
                assert r==0
                L.append(x)
            B.append(L)
        mat=B
        d=p
    return abs(mat[0][0])
def check(H):
    n=len(H)-1
    assert n==242 and H[n]==1
    h=[[comb(n-i+j,j)*H[n-i+j] for j in range(i+1)] for i in range(10)]
    c=sub(mul(h[1],h[2]),h[3])
    def eq(i):
        return sub(mul(h[1],sub(h[i],mul(h[1],h[i-1]))),[-x for x in mul(c,h[i-2])])
    g=0
    for j in [7,9]:
        r=resultant(eq(5),eq(j))
        g=gcd(g,r)
        print('pair 5',j,'bits',r.bit_length(),'gcd bits',g.bit_length())
    def a(i):
        return sub(h[i],mul(h[1],h[i-1]))
    minor=sub(mul(a(5),h[5]),mul(a(7),h[3]))
    r=resultant(eq(5),minor)
    g=gcd(g,r)
    print('pair 5 minor(5,7) bits',r.bit_length(),'gcd bits',g.bit_length())
    for p in range(2,32001):
        k=0
        while g%p==0:
            k+=1
            g//=p
        if k:print('factor',p,k)
    print('remaining gcd bit length',g.bit_length())
    assert g==1
if __name__=='__main__':
    if not __debug__:raise ValueError('enable assertions')
    from hilbert41 import polynomial
    check(polynomial())
