"""Count the allowed sign pairs before replacing each alphabet by its affine span."""
from check import F, bad, Z, V, insert, signed
from math import prod
def compute(r):
    Q=[q for q in F if q>r+13 and q not in bad[r]|bad[r+12] and not {r,r+12}&Z[r%2][q]]
    alph=[]
    A={}
    for i,q in enumerate(Q):
        def v(s):return V(q,s-r)|V(q,s-r-12)<<1
        W={v(s) for s in Z[r%2][q]}
        alph.append(W)
        for w in W:insert(A,(w^v(0))<<(2*i))
    E={}
    for j in (0,1):
        for l in bad[r+12*j]:
            insert(E,sum(V(q,l)<<(j+2*i) for i,q in enumerate(Q)))
    B={i:(u,0) for i,u in A.items()}
    intersection=[]
    for u in E.values():
        x,z=u,u
        while x and x.bit_length() in B:
            h,y=B[x.bit_length()]
            x^=h
            z^=y
        if x:B[x.bit_length()]=(x,z)
        else:intersection.append(z)
    assert len(intersection)==1 and intersection[0]
    h=intersection[0]
    def num(W,d):return sum((v^d) in W for v in W)
    common=prod(num(W,h>>(2*i)&3) for i,W in enumerate(alph))
    count=prod(map(len,alph))
    total=(2*count-common)<<(len(E)-1)
    t,k,m,c=signed(r)
    assert (t,k,m)==(len(Q),len(A),len(B))
    loss=2*t-(total-1).bit_length()
    assert total>0 and loss>c
    print(r,len(E),sum(len(W)==3 for W in alph),c,loss,loss-c)
    return loss
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions')
    print('r dim(E) triples linear_bits exact_floor_bits gain')
    print('minimum',min(map(compute,range(1,13))))
