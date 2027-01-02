from fields import polys,poly
from sympy import primerange
from flint import nmod_mat
def ranks(p):
    H,J=polys(p)
    x=poly([0,1],p)
    lam=(J*pow(3,-1,p))%H
    v=poly([1],p)
    rows=[]; vals=[]
    for i in range(p//6):
        rows.append(v)
        v=(v**p*lam)%H
    def rank(g):
        if g.degree()==0:return 0
        return nmod_mat([[int(z[i]) for i in range(g.degree())]for z in (v%g for v in rows)],p).rank()
    r=rank(H)
    missing=[]
    for g,e in H.factor()[1]:
        d=g.degree();k=rank(H//g)
        if k+d==r:missing.append(d)
    return r,sorted(missing)

if __name__=="__main__":
    print("p 1+pf rank degrees of orbits removable with full rank loss")
    for p in primerange(13,258):
        if p%6==1:
            d,w=ranks(p)
            assert w
            print(p,1+p*(p//6),d,*w)
