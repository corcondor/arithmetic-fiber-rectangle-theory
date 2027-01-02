"""Certificate on a space containing the regular Cartier module."""
from flint import nmod_mat,nmod_poly
from differential import equations, window, images
from regular import regular
from states import packed, digits


def pivots(M):
    a,r=M.rref()
    return [next(j for j in range(a.ncols()) if a[i,j]) for i in range(r)]


def test(p):
    f,g=equations(p)
    z,pts=window(p,f,g)
    assert all(2*(p-k)-j+1 >= 0 for i,j,k in pts)
    e=max(2*p-4+2*(i+j-k) for i,j,k in pts)
    limit=((p+2)*(p+3)*e)//12
    print('p',p,'facets',len(z),'generators',len(pts),'weight',e,'bound',limit,flush=True)
    rows,d=images(p,pts,f,g,limit+1)
    print('time-series coefficients computed')
    # Select independent rows and columns in a small projection.
    size=min(320,limit//p+1)
    M=nmod_mat([list(row[:size]) for row in rows],p)
    vi=pivots(M.transpose())
    vj=pivots(M)
    r=len(vi)
    assert r==len(vj) and r*(p-1)**2<2**32
    print('rank in projection',r,'last pivot index',max(vj))
    def select(a):
        return nmod_mat([[row[j] for j in vj] for row in a],p)
    basis=[rows[i] for i in vi]
    inv=select(basis).inv()
    coord=select(rows)*inv
    # Check every relation through the degree bound. Packing is exact.
    big=[packed(list(b)) for b in basis]
    for i,row in enumerate(rows):
        comb=sum(int(coord[i,j])*big[j] for j in range(r))
        assert bytes(x%p for x in digits(comb,limit+1))==row
    print('all rows certified through',limit)
    n=max(vj)+1
    m=(n-1)*p+1
    assert m<=limit+1
    ds=d.inverse_series_trunc(m)
    now=[]
    for row in basis:
        h=(nmod_poly(list(row[:m]),p)*ds).truncate(m)
        shifted=nmod_poly([int(h[p*i]) for i in range(n)],p)
        cur=(shifted*d.truncate(n)).truncate(n)
        now.append([int(cur[i]) for i in range(n)])
    C=select(now)*inv
    h=C.minpoly()
    print('image rank',C.rank(),'minimal polynomial degree',h.degree())
    print('factors',sorted((q.degree(),s,str(q) if q.degree()<5 else '') for q,s in h.factor()[1]))
    print('characteristic',sorted((q.degree(),s,str(q) if q.degree()<5 else '') for q,s in C.charpoly().factor()[1]))
    print('polynomial',list(map(int,h.coeffs())))
    # Verify the reported annihilator by exact matrix multiplication.
    I=nmod_mat([[int(i==j) for j in range(r)] for i in range(r)],p)
    s=I
    for k in range(h.degree()-1,-1,-1):
        s=s*C+int(h[k])*I
    assert s==I*0
    assert r == {17:13, 29:46, 41:97}[p] and C.rank()==r
    assert max(m for a,m in h.factor()[1]) <= 2
    if p==41:
        x=nmod_poly([0,1],p)
        R=nmod_poly(regular(),p)
        assert R.gcd(x**6-1).degree()==0
        assert R.gcd(x**5-1)==x-16
        assert C.charpoly()==R*(x-1)**10*(x+1)**5*(x*x+x+1)*(x*x-x+1)
        assert h==R*(x**6-1)
        assert h.gcd(h.derivative()).degree()==0
        assert r==97 and len(pts)==3512 and (e,limit)==(80,12613)
        print('p=41 charpoly R*(X-1)^10*(X+1)^5*Phi_3*Phi_6')
        print('p=41 minimal polynomial R*(X^6-1), simple fifth root 16')
    return h


if __name__=='__main__':
    import sys
    for p in (list(map(int,sys.argv[1:])) or [17,29,41]):
        test(p)
