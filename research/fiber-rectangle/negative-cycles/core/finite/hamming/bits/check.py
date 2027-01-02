"""Checks for rows.pdf. Python >=3.10, standard library.
Triangular calculation uses no binomial criterion or moving exponential.
"""
from laurent import expand,Poly
import laurent

def v(a):
    return (a&-a).bit_length()-1 if a else 10**6

def seed(N,prec):
    mask=(1<<prec)-1
    w=[0,1]
    g=[0,1]
    for n in range(2,N+1):
        w.append(sum(w[n-i]*(1-2*i)*g[i] for i in range(1,n))&mask)
        g.append(sum(i*w[n+1-i]*w[i] for i in range(1,n+1))&mask)
    def T(a):
        return [0]+[sum(i*w[n+1-i]*a[i] for i in range(1,n+1))&mask for n in range(1,N+1)]
    square=[0,0]+[sum(w[i]*w[n-i] for i in range(1,n))&mask for n in range(2,N+2)]
    K=[0]+[sum(w[i]*square[n+2-i] for i in range(1,n+1))&mask for n in range(1,N+1)]
    return T(T(g)),K

def row(m,F,K,prec):
    b=[0]*m+[1]
    for k in range(m-1,0,-1):
        d=m-k
        l=v(d)
        a=2*k*k*sum(K[r-k]*(r+1)*b[r] for r in range(k+1,m+1))
        assert not a%2**l
        prec-=max(0,l-1)
        mod=1<<prec
        b[k]=(a>>l)*pow(d>>l,-1,mod)%mod
    assert prec>=28
    c=sum(F[k]*b[k] for k in range(1,m+1))
    h=v(c)+1-m.bit_count()
    assert v(c)<prec
    scores=[v(b[k])+k.bit_count()-m.bit_count() for k in range(1,m+1)]
    return h,scores

def static():
    for m in range(16):
        H,z,w,U,dx=expand(5,m)
        assert H.get(0,0)==20
        if not m%2:continue
        for j in range(-16,17):
            if j:
                assert H.get(j,0)%2**(v(j)+1)=={-2:1,-4:6,-8:8}.get(j,0)
        laurent.mod=8
        y=Poly({1:1})
        D=lambda p:z*y*dx(p)
        f=2*m*m*(m+1)
        a=D(U)+f*U*U
        G=1-2*((3*m*m+2*m)*U-(3*m+1)*a+D(a)+f*U*a)
        Q=Poly({-2:1})-1
        e={1:1+2*Q+4*Q*Q,3:1+4*Q+4*Q*Q,5:1+6*Q,7:1}[m%8]
        expected={1:{0:5,2:4,-2:4,-4:4},3:{0:3,2:4,-1:4,-2:6},
                  5:{0:5,2:4},7:{2:4,0:3,-1:4,-2:2,-4:4}}
        assert G*e==expected[m%8]
    print("R, H and static factor identities passed")
def main():
    static()
    N=15*128-1
    D=N//2+32
    F,K=seed(N,D)
    for J,values in {5:[2,3,10,4,4,4,4],7:[1]*7,15:[2,2,4,3,3,3,3]}.items():
        obtained=[row((J<<q)-1,F,K,D)[0] for q in range(1,8)]
        assert obtained==values
        print('J =',J,obtained,flush=True)
    for m in list(range(1,151))+[201,209,267,367,415,511,543,703]:
        h,a=row(m,F,K,D)
        if m in (5,9,13,17,21,33,34,35,39,68):
            print(m, 'v(h) =',h,'minimum =', min(a),'k =',[i+1 for i,vv in enumerate(a) if vv==min(a)])
        if not m%2:continue
        q=v(m+1)
        J=(m+1)>>q
        t,r=divmod(J,8)
        u=m*m*J*(expand(max(5,t.bit_length()+3),m)[0].get(0,0)//4)
        b=((t & (u-1-t))==t)
        threshold=-t.bit_count()
        assert min(a)>=threshold
        assert [k for k in range(1,m+1) if a[k-1]==threshold]==(
              sorted([(r<<q)-1]+([((r-4)<<q)-1] if r>=5 else [])) if b else [])
        assert (h==threshold)==(r<5 and b)
        if r>=5:
            ell=t//2
            parity=(ell & (t-(u+1)//2))==ell
            assert h>=threshold+1
            assert (h==threshold+1)==(parity and t%2==int(r==5))
    print("Sample row supports and sums passed")
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    main()
