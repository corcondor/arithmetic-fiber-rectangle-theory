"""Boundary and normalization certificates over F_41 and F_(41^2)."""
from flint import nmod_poly
from polar import ctx, start, lift, table

P = 41


def shape(z):
    return sorted((f.degree(),e) for f,e in z.factor()[1])


def polar_orders(A):
    lead = nmod_poly([r[-1] for r in A],P)
    x = nmod_poly([0,1],P)
    quad = x*x+34*x+31
    forms = [(x,6),(x+17,14),(x+37,14),(quad,12)]
    assert lead.degree()==58
    assert all(shape(f)==[(f.degree(),1)] for f,_ in forms)
    prod = x**0
    for f,e in forms:
        prod *= f**e
    assert lead==prod*int(lead[58])
    for pol,e in forms[1:]:
        Q,t = ctx(P,pol)
        z = start(P,A,Q,t,2,90)
        assert len(z)==91-e and z[0].degree()==e//2 and z[0][0]!=0
        if e==14:
            # The root z0 is unique and the first derivative in h is a unit.
            roots = z[0].roots()
            assert len(roots)==1 and roots[0][1]==7
            y = roots[0][0]
            assert z[1](y)!=0
            print('T',t,'one branch, ramification 7')
        else:
            for j in range(6):
                f = z[0].factor()[1]
                assert len(f)==1 and f[0][0].degree()==1 and f[0][1]==6
                y = -f[0][0][0]
                n = len(z)
                z = lift(z,Q,y)
                assert len(z)==n-6
            assert shape(z[0])==[(1,1)]*3+[(3,1)]
            print('quadratic T, relative degrees',1,1,1,3)
    print('finite nonzero T and Y infinite',2,8)


def ends(A):
    assert A[0]==[40,1]+[0]*246
    M = [(i,j,c) for i,row in enumerate(A) for j,c in enumerate(row) if c]
    assert max(j for i,j,c in M)==247
    x = nmod_poly([0,1],P)
    def face(terms):
        assert min(i for i,j,c in terms)==0
        f = nmod_poly([],P)
        for i,j,c in terms:
            if i==0:
                assert j>=0
                f[j]=c
        return f
    # h=1/Y and z=T*Y^41
    N = [(41*i+1-j,i,c) for i,j,c in M]
    f = face(N)
    assert f == 37*((x+11)*(x+34)*(x+36))**2
    for t in (30,7,5):
        G = [nmod_poly([],P) for i in range(43)]
        for i,j,c in N:
            if i<43:
                G[i][j]=c
        assert all(v(t)==0 for v in G[:42]) and G[42](t)!=0
        assert all(v.derivative()(t)==0 for v in G[:24])
        e = int((G[0](x+t))[2])*x*x+int(G[42](t))
        deg = shape(e)
        assert deg==([(2,1)] if t==5 else [(1,1),(1,1)])
        print('T=0, polar root',t,'quadratic',e,'degrees',deg)
    print('at zero including Y=1',5,7)
    first = face([(54+j-i,j,c) for i,j,c in M])
    assert shape(first)==[(3,1),(7,1)]
    # h=Y, z=T*Y^2, a power of the unit z removed.
    mid = face([(118+j-2*i,i-64,c) for i,j,c in M])
    md = [(1,1),(1,1),(3,1),(9,1),(24,1),(39,1)]
    assert mid.degree()==77 and shape(mid)==md
    print('T infinite, face degrees',shape(first),md)
    # h=1/T, z=Y/T
    last = face([(305-i-j,j,c) for i,j,c in M])
    q = x*x+40*x+4
    assert shape(q)==[(2,1)]
    assert last==int(last[247])*x**164*(x+6)*q**41
    tangent = nmod_poly([],P)
    for i,j,c in M:
        if i+j==304:
            tangent[j]=c
    assert tangent.gcd(q).degree()==0
    print('T infinite, last two nonzero factors, degrees 1,2 with indices 1,41')
    print('at infinity',3,5)


if __name__=='__main__':
    A=table(P)
    polar_orders(A)
    ends(A)
