"""One more digit at the 11-adic exceptional sections, Python 3 + NumPy."""
import numpy as np
import sys
from pathlib import Path
from functools import cache
base=Path(__file__).resolve().parents[1]
if not (base/'sixteenth').is_dir():
    base=base.parent/'finite'
sys.path.insert(0,str(base/'sixteenth'))
import structural as S
from plus import all11, diag, eleven, polynomial, pair
p=11
def pairmul(F,G):
    """Array product by naive shifts with exponents starting at the given offsets."""
    out=np.zeros(tuple(a+b-1 for a,b in zip(F.shape,G.shape)),dtype='int32')
    if F.size>G.size:F,G=G,F
    for i,j in zip(*np.nonzero(F)):
        out[i:i+G.shape[0],j:j+G.shape[1]]+=F[i,j]*G
    return out%121

def polynomial2():
    lines=['07374A8216','7647114023','235116A427','5069812418',
           '0082A87599','0026849A35','0024743302','0773214824',
           '0807735164','0026218337','05750A7986','0923731681','9281300000']
    Z=np.array([[int(c,11) for c in row] for row in lines],dtype='int32').T
    P=np.zeros((6,13),dtype='int32')
    for (i,j),c in eleven.load()['P'].t.items():
        P[i,j]=c
    Q=pairmul(P,Z[:5,-1:])
    Q[:,:12]+=11*Z[:,:12]
    assert Q[0,0]==0 and Q[0,1]%11!=0
    return Q%121

def mats(P=None):
    if P is None:P=polynomial2()
    A=np.zeros((10,14),dtype='int32')
    A[:,1:]=P*np.arange(13)%121
    B=P   # shift in y by -1
    E=F=B
    for _ in range(9):E=pairmul(E,B)
    diff=pairmul(E,B)
    diff[::11,::11]-=B
    assert np.all(diff%11==0)
    diff=diff//11%11
    J=pairmul(E%11,diff)%11
    K=pairmul(E%11,E%11)%11
    def matrix(H,ix,iy,jx,jy):
        r=np.arange(11,dtype='int32')[:,None,None,None,None]
        i=np.arange(jx,dtype='int32')[None,:,None,None,None]*11+r-np.arange(ix,dtype='int32')[None,None,None,:,None]
        j=np.arange(jy,dtype='int32')[None,None,:,None,None]*11-np.arange(iy,dtype='int32')[None,None,None,None,:]
        a=(i>=0)&(i<H.shape[0])&(j>=0)&(j<H.shape[1])
        return np.where(a,H[i%H.shape[0],j%H.shape[1]],0).reshape((11,jx*jy,ix*iy))
    T=matrix(E,10,14,10,14)
    W=matrix(J,10,14,19,25)
    V=matrix(K,19,25,19,25)
    a=np.zeros(10*14,dtype='int32')
    c=np.zeros(19*25,dtype='int32')
    a[1]=pow(int(P[0,1]),-1,121)
    c[2]=int(a[1])**2%11
    return (T,W,V), (A.ravel(),np.zeros_like(c)), (a,c)

def advance(state,ops,d):
    T,W,V=ops
    A,C=state
    return T[d]@A%121,(V[d]@C-W[d]@A)%11

def weights(ops,output,n):
    T,W,V=ops
    a,c=output
    R=[]
    for i in range(n):
        x,y=a,c
        for d in reversed(list(digits(i))):
            x,y=(x@T[d]-11*(y@W[d]))%121,y@V[d]%11
        R.append(np.r_[x,11*y])
    return np.array(R)
def digits(n):
    while n:
        yield n%11
        n//=11
def word(n,h):
    return [(n//11**i)%11 for i in range(h)]

def states(h,n):
    ops,s,r=mats()
    W=weights(ops,r,11*n)
    for _ in range(h-1):s=advance(s,ops,0)
    a,c=s
    for _ in range(h-1):
        T,D,V=ops
        a=a.reshape(-1,140).T
        c=c.reshape(-1,475).T
        a,c=(T@a%121).transpose(0,2,1).reshape(-1,140),(V@c-D@a).transpose(0,2,1).reshape(-1,475)%11
    f=(W@np.hstack((a,c)).T)%121
    return f.reshape(n,11,-1).reshape(n,-1).T

def phases(h,n):
    B,A,E=pair(polynomial(all11.TABLES[0]))
    def down(k):
        a=A
        for _ in range(k-1):a=(a*E).cartier()
        return np.array(diag(a,B,n+1),dtype='int32')
    return down(2*h-1),down(2*h)

def diag(A,D,n):
    M=n+1
    denom=np.zeros(M,dtype='int32')
    x=np.zeros((M,M),dtype='int32')
    for (i,j),u in A.t.items():
        if i<M and j<M:x[i,j]=u
    for (i,j),u in D.t.items():
        if not i and j<M:denom[j]=u
    inverse=[pow(int(denom[0]),-1,11)]
    for j in range(1,M):
        inverse.append(-inverse[0]*(denom[1:j+1]@inverse[::-1])%11)
    for i in range(M):
        for (u,v),d in D.t.items():
            if 0<u<=i and v<M:x[i,v:]-=d*x[i-u,:M-v]
        x[i]=np.convolve(x[i]%11,inverse)[:M]%11
    return x.diagonal()
def step_poly():
    P=np.array([[int(c,11)for c in row]for row in all11.TABLES[0].split()],dtype='int32')
    z=['00A8189A7109A','8459295242A61','05428583A8002','0439529A030A8',
       '0A71553868788','0343154AA1259','0A8608477838A','0543983862906',
       '071754A6A2018','07A7240A48819','014A675A90903','000931546A9A1','0745260000000']
    Z=np.array([[int(c,11)for c in row]for row in z],dtype='int32').T
    R=Z[:,:12]
    D=Z[1:6,12:]
    U=np.vstack([np.zeros((1,13),dtype='int32'),pairmul(P,D)])
    U[:,:12]+=p*R
    return U%121,P,R,D

def verify_cert():
    Poly=eleven.Poly
    P=polynomial(all11.TABLES[0]).expand()
    data={}
    for row in Path(__file__).with_name('step17.cert').read_text().splitlines():
        name,*strings=row.split()
        assert len(strings)==7 and all(len(s)==12 for s in strings)
        data[name]=Poly({(i,j):int(c,11) for i,s in enumerate(strings)
                             for j,c in enumerate(s)})
    x=Poly({(1,0):1})
    y=Poly({(0,1):1})
    Q=data['Q'].expand()
    assert Q.t[0,0]==9
    R=sum((data['R'+str(i)].expand(i) for i in range(11)),Poly({}))
    H=sum((data['H'+str(i)].expand(i) for i in range(11)),Poly({}))
    assert data['H0'].expand().t==(Q*y).t
    assert (0,0) not in R.t and R.t[1,0]==9
    F=Q*Q*(R-x*Q)-R*R*R.dx()+2*x*R*(R*R.dx()).dx()
    G=x*x*Q*Q*Q*H-R*R*R*(Q-2*x*(H+x*H.dx()).dx())
    for name,A in [('step-W',F),('step-H',G)]:
        q=A.quotient(P)
        print(name,'identity verified, quotient terms',len(q.t))

def convolution(x,y,M):
    n=len(x)
    assert n==len(y) and n*1330**2<2**64
    def pack(v):
        return int.from_bytes(v.astype('<u8').tobytes(),'little')
    z=(pack(x)*pack(y))&((1<<(64*n))-1)
    return np.frombuffer(z.to_bytes(8*n,'little'),dtype='<u8').astype(np.int64)%M

def first_check(C,Q,M):
    n=len(C)
    a=np.zeros(n,dtype='int64')
    a[0]=1
    z=np.zeros(n,dtype='int64')
    for j in range(Q.shape[1]):
        for i,u in enumerate(Q[:,j]):
            z[i:]+=a[:n-i]*u
        if j<Q.shape[1]-1:a=convolution(a,C,M)
    assert np.all(z%M==0)

def step_values(h):
    _,P,R,D=step_poly()
    # The lifted root of P and the correction -11/X times R/(D P_y).
    U=np.zeros((10,13),dtype='int32')
    U[:len(P)]=P
    ops,s,r=mats(U)
    a,c=s
    for _ in range(2*h-1):
        a,c=advance((a,c),ops,0)
    vals=weights(ops,r,11)@np.r_[a,c]%121
    B=pairmul(P,D)%11
    E=B
    for _ in range(9):E=pairmul(E,B)%11
    A=np.zeros((13,13),dtype='int32')
    A[:,1:]=R
    def section(A,d):
        C=pairmul(A,E)%11
        m=np.zeros_like(A)
        v=C[d::11,0::11]
        m[:v.shape[0],:v.shape[1]]=v
        return m
    assert not A[0,0]
    A=section(A,1)
    for _ in range(2*h-2):A=section(A,0)
    z=[section(A,i)[0,1]*pow(int(B[0,1]),-1,11)%11 for i in range(11)]
    return (vals-11*np.array(z))%121

def effective(h,recover,n=66):
    # supplied by the driver
    raw=states(h,n)
    W,H=phases(h,n*11)
    steps=step_values(h)
    assert np.all(steps%11==H[:11])
    J=np.array([0 if i%11==0 else pow(i,-1,11)*int(u)%11 for i,u in enumerate(W)],dtype='int32')
    ids=np.array([b for b in range(len(raw)) if b%11],dtype='int32')
    c=raw[ids]
    bad=np.all(c%11==0,axis=1)
    g=c%11
    T=11**(h-1)
    W2=np.zeros_like(g)
    for i,b in enumerate(ids):
        z=b%T
        Z=raw[z::T].T.flatten()%11
        size=n if bad[i] else 11
        v=b//T
        end=(size-1)*11+v+1
        W2[i,:size]=np.convolve(Z[:end],J[:end])[v:end:11]%11
    w=2*(ids%121)**2%121
    c2=(c+11*(w[:,None]%11)*W2)%121
    g[bad]=c2[bad]//11
    V=np.zeros((len(ids),11),dtype='int32')
    V[:,0]=1
    F=np.zeros_like(V)
    for i in range(11):
        if i:
            a=V[:,:i]@steps[i:0:-1]%121
            V[:,i]=a*w*pow(i,-1,121)%121
        F[:,i]=np.sum(V[:,:i+1]*c2[:,i::-1],axis=1)%121
    # Among primary nonzero sections of order >=2, F(0) nonzero mod 121 suffices.
    orders=np.zeros_like(V)
    leading=np.zeros_like(V)
    for i in range(1,6):
        sel=(ids%11==i)|(ids%11==11-i)
        z=(g[sel]@S.transfer(H,2*i*i%11)%11).reshape(-1,11,6)
        r=np.argmax(z!=0,axis=2)
        r[~np.any(z!=0,axis=2)]=6
        orders[sel]=r
        leading[sel]=np.take_along_axis(z,(r%6)[:,:,None],axis=2)[:,:,0]
    missing=ids[np.any(orders==6,axis=1)]
    assert np.all(orders[np.any(orders==6,axis=1)]==6)
    assert missing.tolist()=={2:[],3:[1178],4:[10478,14449,14570]}[h]
    assert np.all(~((F%11==0)^(bad[:,None]|(orders>0))))
    assert np.all(~(((F==0)^(orders>0))&bad[:,None]))
    remain=orders.copy()
    remain[(orders>1)&(~bad[:,None])&(F!=0)]=0
    print('h',h,'sections',len(ids),'vanishing',sum(bad))
    if len(missing):
        third=np.array(recover(h,raw,missing)).reshape(-1,11)
        remain[np.any(orders==6,axis=1)]=third
    else:third=np.array([],dtype=int)
    for name,arr in [('primary',orders[~bad]),('second',orders[bad&(orders[:,0]!=6)]),('third',third),('combined',remain)]:
        print(name,'order counts',*np.bincount(arr.ravel(),minlength=6),'sum',arr.sum())
    assert remain.sum()=={2:116,3:1168,4:11982}[h]
    return raw
