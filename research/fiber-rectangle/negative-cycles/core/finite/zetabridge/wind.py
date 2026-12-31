"""Check the winding series via a lifted walk and independent U-series.
Python 3.10+, no external packages. Run with assertions enabled.
"""
from cubic import K,discrepancy

A=[1]
for i in range(1,len(K)-1):
    A.append(-sum(K[j+1]*A[i-j] for j in range(1,i+1)))
assert A[:4]==[1,3,-24,577]


def product(a,b,p):
    c=[0]*len(a)
    for i,s in enumerate(a):
        if s:
            for j,t in enumerate(b[:len(c)-i]):
                c[i+j]=(c[i+j]+s*t)%p
    return c


def jet(j,r,p):
    # z^2 d_j(z), with the pole factors removed at z=0.
    shift=2-2*int(j%p==0)-int((j+1)%p==0)
    c=[0]*shift+[(r-j)*pow(2,-1,p)%p,-pow(2,-1,p)%p]
    c += [0]*(2*p-len(c))
    for u in (j,j,j+1):
        if u%p:
            for i in range(len(c)):
                c[i]=((c[i]-(c[i-1] if i else 0))*pow(u,-1,p))%p
    return c


def cyclic(p,r,w):
    # Traces through all windings 0..w. The position is lifted to Z.
    jets=[jet(j,r,p) for j in range(p)]
    b=[0]*(w+1)
    def pole(v,n,k):
        return v[2*n-k] if 2*n>=k else 0
    for j in range(p):
        rows={0:[1]+[0]*(2*p-1)}
        for n in range(1,p):
            nxt={}
            for pos,weight in rows.items():
                v=product(weight,jets[(j+pos)%p],p)
                # Each step still available after this one can move down by 1.
                for i in range(w*p+(p-1-n)-pos+2):
                    a=A[i]%p
                    dest=pos+i-1
                    if a:
                        u=nxt.setdefault(dest,[0]*(2*p))
                        for l,y in enumerate(v):
                            u[l]=(u[l]+a*y)%p
            rows=nxt
            for e in range(w+1):
                v=rows.get(e*p,[0]*(2*p))
                b[e]=(b[e]+pow(n,-1,p)*(pole(v,n,3)-2*pole(v,n,p+2)))%p
    return b


if __name__=="__main__":
    for p,r,w in [(5,3,4),(7,1,4),(7,4,3),(11,6,2),(13,5,2)]:
        assert max(w*p+p-1,(w+1)*p)<len(A)
        b=cyclic(p,r,w)
        delta=discrepancy(p,r,w+1)
        i=next((j for j,x in enumerate(delta) if x),len(delta))
        assert not any(b[:i])
        if i<len(delta):
            assert (2*b[i]+2*r*r*(r+1)*delta[i])%p==0
        print("p",p,"r",r,"B",b,"delta",delta)
