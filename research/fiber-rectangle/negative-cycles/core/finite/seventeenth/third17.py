"""The four remaining sections, evaluated modulo 11^3."""
from twolift import *

def polynomial3():
    lines=['0411350934015172','3368412703A2A4A2','948A774148331920',
           '4389949522788267','4743713A02123602','5630778432508220',
           '0799036703085277','05A70711607456A6','000107395495357A',
           '0793717576850301','08921635A4276861','0138331805929011',
           '18A1184000000000']
    Z=np.array([[int(c,11) for c in row] for row in lines],dtype='int32').T
    F=polynomial2()
    Q=np.zeros((16,13),dtype='int32')
    for i,a in enumerate(Z[:7,-1]):Q[i:i+10]+=a*F
    Q[:,:12]+=121*Z[:,:12]
    assert Q[0,0]==0 and Q[0,1]%11!=0
    return Q%1331

def pm(F,G,M):
    # Kronecker substitution in two variables.
    n,m=tuple(a+b-1 for a,b in zip(F.shape,G.shape))
    def packed(x):
        a=np.zeros((len(x),m),dtype='<u8')
        a[:,:x.shape[1]]=x%M
        return int.from_bytes(a.tobytes(),'little')
    assert min(F.size,G.size)*(M-1)**2<2**64
    z=packed(F)*packed(G)
    return (np.frombuffer(z.to_bytes(n*m*8,'little'),dtype='<u8').reshape(n,m)%M).astype('int32')

def pm37(X,Y,M):
    # Only used for single-digit powers or small factors.
    if X.size>Y.size:X,Y=Y,X
    n,m=tuple(a+b-1 for a,b in zip(X.shape,Y.shape))
    out=np.zeros((n,m),dtype='int32')
    assert X.size*(M-1)**2<2**31
    for i,j in zip(*np.nonzero(X)):
        out[i:i+Y.shape[0],j:j+Y.shape[1]]+=X[i,j]*Y
    return out%M

@cache
def build():
    Q=polynomial3()
    E={1:Q}
    for i in range(2,31):
        M=1331 if i<=11 else (121 if i<=20 else 11)
        E[i]=pm37(E[i-1]%M,Q%M,M)
    D=E[11].copy()
    D[::11,::11]-=Q
    assert not (D%11).any()
    D=D//11%121
    # E[10], E[20], E[30] represent B^10,B^20,B^30.
    X=pm(E[10],D,121)
    return E[10],(-X)%121,E[20],pm(X,D,11),(-2*pm(E[20],D,11))%11,E[30]

def shape(u):
    return 15*u+1,11*u+3

@cache
def operator(d):
    def op(Q,j,k):
        a,b=shape(j)
        x,y=shape(k)
        s=np.zeros((Q.shape[0]+a+11,Q.shape[1]+b+11),dtype='int32')
        s[:Q.shape[0],:Q.shape[1]]=Q
        i=11*np.arange(x)[:,None,None,None]+d-np.arange(a)[None,None,:,None]
        t=11*np.arange(y)[None,:,None,None]-np.arange(b)[None,None,None,:]
        return s[i,t].reshape(x*y,a*b)
    return tuple(op(Q,j,k) for Q,(j,k) in zip(build(),[(1,1),(1,2),(2,2),(1,3),(2,3),(3,3)]))

def apply(T,a,b,c):
    E,D,F,G,H,J=T
    return (E@a)%1331,(D@(a%121)+F@b)%121,(G@(a%11)+H@(b%11)+J@c)%11

@cache
def weights3(n):
    P=polynomial3()
    rows=[]
    for i in range(n):
        a,b,c=(np.zeros(np.prod(shape(j)),dtype='int32') for j in (1,2,3))
        v=pow(int(P[0,1]),-1,1331)
        a[1]=v
        b[2]=v**2%121
        c[3]=v**3%11
        for d in reversed(list(digits(i))):
            E,D,F,G,H,J=operator(d)
            a,b,c=(a@E+11*(b@D)+121*(c@G))%1331,(b@F+11*(c@H))%121,(c@J)%11
        rows.append(np.r_[a,11*b,121*c])
    return np.array(rows,dtype='int32')

def evaluate(h,b,n):
    P=polynomial3()
    A=np.zeros(shape(1),dtype='int32')
    A[:,1:]=P*np.arange(13)%1331
    s=(A.ravel(),np.zeros(np.prod(shape(2)),dtype='int32'),np.zeros(np.prod(shape(3)),dtype='int32'))
    for i in [0]*(h-1)+word(b,h):
        s=apply(operator(i),*s)
    v=np.concatenate(s)
    return weights3(n)@v%1331

def Hlong(k,n):
    T,X,L=S.matrices(polynomial(all11.TABLES[0]))
    for _ in range(k-1):
        X=T[0]@X%11
    return S.coefficients(T,L,n-1)@X%11

def recover(h,f,bad):
    n=66
    H=Hlong(2*h,n+1)
    Hw=Hlong(2*h-1,n*11)
    Hj=Hlong(2*h-2,n*121)
    def jtab(H):
        return np.array([0 if i%11==0 else pow(i,-1,11)*int(y)%11 for i,y in enumerate(H)],dtype='int32')
    J1,J2=jtab(Hw),jtab(Hj)
    recovered=[]
    for b in bad:
        t=evaluate(h,b,n)
        assert np.all(t%121==0)
        w=2*b*b%11
        res=t//121
        for ell,J in enumerate([J1,J2],1):
            P=11**ell
            T=11**(h-ell)
            Z=f[b%T::T].T.flatten()
            assert np.all(Z%(11**(2-ell))==0)
            Z=Z//(11**(2-ell))%11
            v=b//T
            M=np.arange(n)*P+v
            res+=w*np.array([Z[:j+1]@J[j::-1] for j in M],dtype='int32')
        g=res%11
        values=(g@S.transfer(H,w)%11).reshape(11,6)
        
        assert np.all(np.any(values!=0,axis=1))
        order=np.argmax(values!=0,axis=1)
        print('third order b',b,*order,'sum',sum(order))
        recovered.extend(order)
    return recovered
