"""Second field derivative of the thermal crossing at zero field.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from fractions import Fraction as Q
from wells import table,levels

def series():
    A=[Q(0) for _ in range(18)]
    B=A[:]
    C=A[:]
    for s in [1,-1]:
        E=[(v+38)//4 for v in levels(table(s))]
        for i,u in enumerate(E):
            A[u]+=s
            for j in range(13):
                k=i^(1<<j)
                if i<k:
                    v=E[k]
                    if u==v:C[u]+=s
                    else:
                        w=Q(s,4*(v-u))
                        B[u]+=w
                        B[v]-=w
    return A,B,C

def enclose(a,q,r):
    return (sum(b*(q if b>=0 else r)**i for i,b in enumerate(a)),
            sum(b*(r if b>=0 else q)**i for i,b in enumerate(a)))

def prod(i,j):
    z=[u*v for u in i for v in j]
    return min(z),max(z)

def inv(i):
    assert i[0]*i[1]>0
    return 1/i[1],1/i[0]

def add(i,j):
    return i[0]+j[0],i[1]+j[1]

def run():
    A,B,C=series()
    for name,u in zip("ABC",[A,B,C]):print(name,*u)
    den=10**16
    q,r=Q(5334233428487191,den),Q(5334233428487192,den)
    th=(Q(1571099764551789,den),Q(1571099764551790,den))
    qt=enclose([4*i*t for i,t in enumerate(A)],q,r)
    num=prod(th,add(enclose(B,q,r),prod(th,enclose(C,q,r))))
    c=prod(inv(qt),num)
    assert qt[1]<0 and Q(13787366,10**10)<c[0]<=c[1]<Q(13787367,10**10)
    k=10**10
    print("Curvature coefficient of beta J, bounds divided by",k,c[0]*k//1,c[1]*k//1+1)
if __name__=="__main__":
    run()
