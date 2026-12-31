"""F_p[q]/q^7 and t^p=w(q). Standard Python only."""
def inverse(a,p):
 n=len(a)
 M=[list(row)+[int(i==j) for j in range(n)] for i,row in enumerate(a)]
 for j in range(n):
    i=next(i for i in range(j,n) if M[i][j]%p)
    M[i],M[j]=M[j],M[i]
    t=pow(M[j][j],-1,p)
    M[j]=[(u*t)%p for u in M[j]]
    for i in range(n):
        if i!=j and M[i][j]:
            M[i]=[(x-M[i][j]*y)%p for x,y in zip(M[i],M[j])]
 return [row[n:] for row in M]
def solve(a,v,p):return [(-sum(x*y for x,y in zip(row,v)))%p for row in a]
def cubics(p):
 for h in range(p):
    c=[1]
    for _ in range(p//2):
        d=[0]*(len(c)+3)
        for j,x in enumerate(c):
            d[j]+=h*x
            d[j+1]-=pow(3,-1,p)*x
            d[j+3]+=4*x
        c=[v%p for v in d]
    if c[p-1]==0:
        assert c[p-2]
        yield h,c[p-2]
class Ring:
 def __init__(self,p,n):
    self.p,self.n=p,n
    self.w=[0]*n
 def zero(self):return [[0]*self.p for _ in range(self.n)]
 def mul(self,a,b):
    p=self.p
    c=self.zero()
    for l in range(self.n):
        conv=[0]*(2*p)
        for j in range(l+1):
            right=[(k,v) for k,v in enumerate(b[l-j]) if v]
            for i,x in enumerate(a[j]):
                if x:
                    for k,v in right:conv[i+k]+=v*x
        for i in range(p):c[l][i]+=conv[i]
        for j,v in enumerate(self.w[:self.n-l]):
            if v:
                for i in range(p):c[l+j][i]+=v*conv[i+p]
    return [[x%p for x in row] for row in c]
 def scale(self,a,f):return [[v*f(i)%self.p for i,v in enumerate(row)] for row in a]
 def inv(self,u):
    p=self.p
    v=self.zero()
    v[0][0]=pow(u[0][0],-1,p)
    for i in range((p*self.n).bit_length()):
        g=self.mul(u,v)
        g[0][0]-=2
        v=self.mul(v,self.scale(g,lambda j:-1))
    assert self.mul(u,v)==[[1]+[0]*(p-1)]+self.zero()[1:]
    return v
 def residual(self,u,l):
    p=self.p
    v=self.mul(u,u)
    c=self.mul(v,u)
    b=self.zero()
    b[0][1]=1
    t=self.mul(b,v)
    t2=self.mul(b,self.mul(b,u))
    y=[((i-2)*(i-3)*x-2*t2[l][i]+2*v[l][i]+(2*t[l-1][i] if l else 0))%p for i,x in enumerate(u[l])]
    saved=y[6]
    y[6]=(u[l][1]-(v[l-1][2]+7*pow(6,-1,p)*c[l-1][4] if l else 0))%p
    return y,saved
 def pole(self,h,c):
    p=self.p
    u=self.zero()
    for i in range(p-1):
        if not i:u[0][i]=-3%p
        elif i==6:u[0][i]=3*h*pow(28,-1,p)%p
        else:
            a=2*(u[0][i-2] if i>=2 else 0)-2*sum(u[0][j]*u[0][i-j] for j in range(1,i))
            u[0][i]=a*pow((i-6)*(i+1),-1,p)%p
    assert self.residual(u,0)==([0]*p,0)
    a=Ring(p,2)
    v=[u[0][:],[0]*p]
    columns=[]
    for i in range(p):
        if i==p-1:a.w[1]=1
        else:v[1][i]=1
        columns.append(a.residual(v,1)[0])
        v[1][i]=0
    a.w[1]=0
    base=a.residual(v,1)[0]
    inv=inverse([[(x-b)%p for x in row] for row,b in zip(zip(*columns),base)],p)
    for l in range(1,self.n):
        sol=solve(inv,self.residual(u,l)[0],p)
        u[l]=sol[:-1]+[0]
        self.w[l]=sol[-1]
        assert self.residual(u,l)==([0]*p,0)
    assert self.w[1]*c%p==3 and not any(self.w[::2])
    assert all(x==0 for l,row in enumerate(u) for i,x in enumerate(row) if (i+l)%2)
    return u
 def obstruction(self,u,r):
    p=self.p
    B=self.mul(self.scale(u,lambda j:j),self.inv(u))
    B[0][0]-=2
    C=self.scale(self.mul(B,B),lambda j:-1)
    C[0][2]+=2
    J=[[0]+row[:-1] for row in u]
    def row(i,j,l):
        k=(i-j)%p
        def entry(d):
            return (j*(j-1)*B[d][k]+j*C[d][k]+(4*r*J[d-1][k] if d else 0)
                    +(j*(j-1)*(j-2) if i==j and d==0 else 0))
        if not i or i>=j:return entry(l)%p
        return sum(self.w[d]*entry(l-d) for d in range(1,l+1))%p
    idx=[i for i in range(p) if i!=5]
    mat=inverse([[row(i,j,0) for j in range(1,p)] for i in idx],p)
    phi=self.zero()
    res=[]
    for l in range(self.n):
        def rhs(i):
            return (4*J[l][i]+sum(row(i,j,l-d)*v for d in range(l+1) for j,v in enumerate(phi[d]) if v))%p
        phi[l]=[0]+solve(mat,[rhs(i) for i in idx],p)
        assert not any(rhs(i) for i in idx)
        res.append(rhs(5))
    assert phi[0][5]*75%p==1
    assert res[2]*2%p==3*(r+1)*(6*r+1)%p
    assert not any(res[1::2]) and not res[0]
    return res
if __name__=='__main__':
    if not __debug__:raise ValueError("Enable assertions")
    tot=0
    print('p h c w1 w3 w5 res2 res4 res6 for r=-1/6')
    for p in [13,17,19,23,29,31,37,41,43,61,71,79]:
        for h,c in cubics(p):
            a=Ring(p,7)
            u=a.pole(h,c)
            R=a.obstruction(u,-pow(6,-1,p))
            a.obstruction(u,1)
            print(p,h,c,*a.w[1::2],*R[2::2],flush=True)
            tot+=1
    print('Checked',tot,'centred solutions.')
