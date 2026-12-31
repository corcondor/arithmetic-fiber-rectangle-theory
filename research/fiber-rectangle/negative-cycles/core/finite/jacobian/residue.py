"""Residues at six branches over the quadratic pole."""
from flint import fq_default_poly_ctx, nmod_poly
from polar import start, lift, table
from differential import equations, window
p=41

def local(n=52):
    Q=fq_default_poly_ctx(41,6,'z')
    x=Q.gen()
    K=Q.base_field()
    t=(x*x+34*x+31).roots()[0][0]
    raw=table(p)
    a=start(41,raw,Q,t,2,n+61)
    assert t**p!=t and t**(p*p)==t
    z=Q.zero()
    for j in range(6):
        r=a[0].roots()
        assert len(r)==1 and r[0][1]==6
        y=r[0][0]
        z=z+x**j*y
        a=lift(a,Q,y)
    roots=a[0].roots()
    assert len(roots)==6
    w=next(y for y,e in roots if y**(41**2)!=y)
    assert w**(p**6)==w and w**(p**2)!=w
    # Newton step in the last coordinate. The series z is h^(-2)/A.
    def at(w,m):
        # construct polynomial in h of the coefficients for each power of w
        b=Q.zero()
        d=Q.zero()
        for j in range(max(row.degree() for row in a[:m]),-1,-1):
            d=(d*w+b).truncate(m)
            v=Q([row[j] for row in a[:m]])
            b=(b*w+v).truncate(m)
        return b,d
    q=Q([w])
    j=1
    while j<n:
        j=min(2*j,n)
        b,d=at(q,j)
        q=q-(b*d.inverse_series_trunc(j)).truncate(j)
    assert at(q,n)[0].is_zero()
    A=(z+q*x**6).inverse_series_trunc(n)
    T=x+t
    B=(-x*A-2*T*(x*A.derivative()-2*A)).truncate(n)
    f,g=equations(p)
    fac,pts=window(p,f,g)
    Z=Q.zero()
    def deriv(h,cap):
        u,v=Z,Z
        maxa=max(2*i+3*j for i,j,k in h)
        assert maxa<=cap
        ap=[Q.one()]
        bp=[Q.one()]
        for y,s,c in ((ap,A,max(i for i,j,k in h)),(bp,B,max(j for i,j,k in h))):
            for j in range(c):
                y.append((y[-1]*s).truncate(n))
        U=T.inverse_series_trunc(n)
        val=Z
        for (i,j,k),c in h.items():
            r=cap-2*i-3*j
            a=(c*U**k).truncate(n)*x**r
            val+=a*ap[i]*bp[j]
            if i:u+=i*a*ap[i-1]*bp[j]
            if j:v+=j*a*ap[i]*bp[j-1]
        print('weight',maxa,'val0',val.truncate(n).is_zero())
        assert val.truncate(n).is_zero()
        return u.truncate(n),v.truncate(n)
    u,v=deriv(f,p+2)
    w,z=deriv(g,p+3)
    J=((u*z-v*w)*T**p).truncate(n)
    assert not J.truncate(p) and J[p]!=0
    i,j,k=1,15,28
    assert (i,j,k) in pts
    assert 2*(i-1)+3*(j-1)==p+1
    y=t**(p-k-1)*B[0]**(j-1)/J[p]
    a=y+y**(p**3)
    b=y-y**(p**3)
    assert a**p!=a and b**(p**2)!=b
    print('degree-6 branch, ord(A),ord(B),ord(J)',-2,-3,-p)
    print('residue at generator',i,j,k)
    # Retain only data invariant under conjugation of the branch.
    f=x**0
    for j in range(6):
        f*=x-y**(p**j)
    assert all(c**p==c for c in f.coeffs())
    print('conjugate product',f)
    print('Phi_3 and Phi_6 both detected')

if __name__=='__main__':
    local()
