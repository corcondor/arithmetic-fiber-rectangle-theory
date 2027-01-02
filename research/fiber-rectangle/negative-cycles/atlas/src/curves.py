"""Exact certificate for the K4,n limit body, local inequalities for the
vertex asymptotic, and explicit ranges of exposed points.
Use ordinary Python 3.10+ without -O. No numerical library is needed."""
from collections import Counter
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations, combinations_with_replacement as cwr
from math import comb, lcm

# In a descending chamber, the first four vertices have x uniform on k points.
# Coordinates = 3 * (t1,t2,t3,u1,u2,u3,h,total). Reverse the second triple.
xyz = [(3,3,3), (3,0,0), (1,1,-1), (0,0,0)]
simplex = [(a,b,c,0,0,0,3,3) for a,b,c in xyz] + [
    (0,0,0,c,b,a,-3,3) for a,b,c in xyz]
anchors = dict(Q=(432,0,0), P=(648,108,0), S=(0,0,0),
               V=(216,0,-27), R=(144,-16,16)) # 432*(A,B,W)
def vertices(arc,mid,t,u):
    # t/u along each of the two disjoint edges, measured from the E2 or E3 end
    V = [tuple(a*u for a in p) for p in simplex]
    k = 1 if arc=='H' else 2
    for l,r,flag in [(0,4+k,1),(4,k,2)]:
        V[r if mid&flag else l] = tuple(t*x+(u-t)*y for x,y in zip(simplex[l],simplex[r]))
    return V

def coordinates(v,d=0,z=1):
    # homogeneous quartic vector (A*s^2,B*s,W_eta) times z^2, eta=d/z
    a,b,c,f,g,h,x,s = v
    A = a*a+b*b+c*c+f*f+g*g+h*h
    B = a*b*c+f*g*h
    i,j,k = (a*a-f*f)*z-d*x*s,(b*b-g*g)*z-d*x*s,(c*c-h*h)*z-d*x*s
    return A*s*s*z*z, B*s*z*z, i*j+i*k+j*k

def cross(x,y):
    a,b,c=x
    d,e,f=y
    return (b*f-c*e,c*d-a*f,a*e-b*d)
def tangent(arc,t,u,d=0,z=1):
    F=lambda i:coordinates(vertices(arc,0,t+i,u)[0],d,z)
    # 12 times the derivative at t. Exact for degree <= 4.
    return F(0),tuple(a-8*b+8*c-e for a,b,c,e in zip(F(-2),F(-1),F(1),F(2)))
def supporting_normal(arc,anchor,t,u):
    v,p=tangent(arc,t,u)
    b=anchors[anchor]
    x=tuple(432*y-a*(3*u)**4 for y,a in zip(v,b))
    r=cross(x,p)
    if (arc,anchor) in flip:return tuple(-a for a in r)
    return r
flip=set()
for arc,names,t,u in [('H','QPV',1,4),('J','SRV',38,1000)]:
    for k in names:
        if supporting_normal(arc,k,t,u)[2]<0:flip.add((arc,k))

# Polarizations. There are binom(11,4)=330 coefficients.
I=range(8)
monos=list(cwr(I,4))
ix={v:i for i,v in enumerate(monos)}
diags=[ix[(i,)*4] for i in I]
pol=[]
for m in monos:
    terms=Counter()
    for h in range(1,5):
        for J in combinations(m,h):terms[J]+=(-1)**h
    pol.append(list(terms.items()))
def polar(V,evaluate):
    table={}
    for h in range(1,5):
        for J in cwr(I,h):
            table[J]=evaluate(tuple(map(sum,zip(*(V[i] for i in J)))))
    return [sum(table[J]*v for J,v in a) for a in pol]
def limit_coeff(arc,anchor,mid,t,u):
    a,b,c=supporting_normal(arc,anchor,t,u)
    x,y,z=anchors[anchor]
    value=a*x+b*y+c*z
    def evaluate(Q):
        A,B,W=coordinates(Q)
        return 432*(a*A+b*B+c*W)-value*Q[-1]**4
    return polar(vertices(arc,mid,t,u),evaluate)
def flat_coeff(abc):
    a,b,c=abc
    def evaluate(Q):
        A,B,W=coordinates(Q)
        return 8*W+a*A+b*B-c*Q[-1]**4
    return polar(simplex,evaluate)

@lru_cache(None)
def subdivision(i,j):
    out=[]
    for m in monos:
        h=m.count(i)
        v=[p for p in m if p!=i]
        out.append([(ix[tuple(sorted(v+[i]*k+[j]*(h-k)))],comb(h,k)*(1<<(4-h)))
                    for k in range(h+1)])
    return out
def child(a,i,j):
    # move vertex i to the midpoint, return 16 times the new coefficients
    return [sum(a[k]*c for k,c in row) for row in subdivision(i,j)]

@lru_cache(None)
def inverse(n):
    # transform samples at i/n to Bernstein coefficients, up to positive scale
    if not n:return [[1]]
    pol=[]
    for i in range(n+1):
        a=[R(1)]
        for j in range(n+1):
            if i==j:continue
            c=[R(0)]*(len(a)+1)
            for k,x in enumerate(a):
                c[k]-=x*j/(i-j)
                c[k+1]+=x*n/(i-j)
            a=c
        pol.append([sum(a[k]*comb(t,k)/comb(n,k) for k in range(t+1)) for t in range(n+1)])
    L=lcm(*(z.denominator for r in pol for z in r))
    return [[int(pol[j][i]*L) for j in range(n+1)] for i in range(n+1)]
def transform(matrix,data):
    return [[sum(x*y for x,y in zip(row,col) if x) for col in zip(*data)] for row in matrix]
def bern(data):
    return transform(inverse(len(data)-1),data)

# Each entry = polynomial, left and right endpoints in thousandths, sign on left.
# Coefficients are in increasing degree, leading coefficient positive.
cuts={
 'a':((-1,5,0,2),196,197,-1),
 'b':((1,-19,64,-40,-32,32),328,329,-1),
 'c':((2,-6,-3,1),294,295,1),
 'd':((-1,22,129,112,224),37,R(372,10),-1),
 'e':((-47,1274,-561,-2944,1792),R(376,10),R(377,10),-1),
 'f':((-1,114,-2364,2288,4008,-3072,14336),R(389,10),39,1)
}
def poly(v,x):
    z=0
    for a in v[::-1]:z=z*x+a
    return z
def band(k):
    h,x,y,s=cuts[k]
    x,y=R(x,1000),R(y,1000)
    assert h[-1]>0 and poly(h,x)*s>0 and poly(h,y)*s<0
    dp=[(i+1)*a for i,a in enumerate(h[1:])]
    n=len(dp)-1
    assert all(z[0]*s<0 for z in bern([[poly(dp,(i*y+(n-i)*x)/n)] for i in range(n+1)]))
    for _ in range(70):
        z=(x+y)/2
        if s*poly(h,z)>0:x=z
        else:y=z
    return x,y
bands={k:band(k) for k in cuts}

def remainder_basis(n,h):
    # For each integer node i=0,...,n, construct n! times its Lagrange
    # polynomial and reduce it modulo h by positive pseudo-division.
    cols=[]
    for i in range(n+1):
        v=[comb(n,i)*(-1)**(n-i)]
        for j in range(n+1):
            if i==j:continue
            w=[0]*(len(v)+1)
            for r,x in enumerate(v):w[r]-=j*x;w[r+1]+=x
            v=w
        while len(v)>=len(h):
            top=v.pop()
            offset=len(v)+1-len(h)
            v=[x*h[-1] for x in v]
            for r,x in enumerate(h[:-1]):v[offset+r]-=x*top
        cols.append(v)
    return list(zip(*cols))
@lru_cache(None)
def rem(n,k):
    return remainder_basis(n,cuts[k][0])
@lru_cache(None)
def powers(k):
    a,b=bands[k]
    L=lcm(a.denominator,b.denominator)**(len(cuts[k][0])-2)
    r=range(len(cuts[k][0])-1)
    return [int(a**i*L) for i in r],[int(b**i*L) for i in r]
def signs(row,k):
    if not k:return [(x>0)-(x<0) for x in row[0]]
    lo,hi=powers(k)
    out=[]
    for co in zip(*row):
        if not any(co):out.append(0);continue
        a=sum(x*(u if x>0 else v) for x,u,v in zip(co,lo,hi))
        if a>0:out.append(1);continue
        b=sum(x*(v if x>0 else u) for x,u,v in zip(co,lo,hi))
        assert b<0,("insufficient isolation",k,co)
        out.append(-1)
    return out

def check_rows(row,k,strict=None,arc=None):
    stack=[(row,(),strict)]
    L=Counter()
    while stack:
        row,hist,winners=stack.pop()
        sig=signs(row,k)
        if min(sig)>=0:
            if winners is not None:
                zeros={i for i in I if sig[diags[i]]==0}
                assert zeros==set(winners),(hist,winners,zeros)
                for i,j in combinations(sorted(zeros),2):
                    if isinstance(winners,dict) and winners[i]==winners[j]:continue
                    assert any(sig[ix[(i,)*h+(j,)*(4-h)]]>0 for h in range(1,4)), (hist,i,j,winners)
            L[len(hist)]+=1
            continue
        neg=[i for i,v in enumerate(sig) if v<0]
        assert not any(i in diags for i in neg) and len(hist)<36, (k,hist,neg[:7])
        # Either splitting rule is a heuristic only. All subdomains must pass.
        weight=Counter()
        for t in neg:
            scale=-row[0][t] if not k else -sum(a[t]*b for a,b in zip(row,powers(k)[0]))
            for pair in combinations(sorted(set(monos[t])),2):weight[pair]+=scale
        if arc=="H" and k:
            q=min((monos[t] for t in neg),key=lambda v:len(set(v)))
            i,j=min(combinations(sorted(set(q)),2),key=lambda z:(sig[ix[(z[0],z[0],z[1],z[1])]],q.count(z[0])+q.count(z[1])))
        else:i,j=max(weight,key=weight.get)
        for x,y in [(i,j),(j,i)]:
            left=None if winners is None else winners.copy()
            if isinstance(left,set):left.discard(x)
            if isinstance(left,dict):left.pop(x,None)
            stack.append(([child(a,x,y) for a in row],hist+((x,y),),left))
    return L

def cuts_first(arc,mid):
    if arc=='J' or mid==0:return [(1,5),(5,1)] # include V
    if mid==3:return [(0,4),(4,0)] # include P
    return [None]
def split(row,edge):
    return [child(z,*edge) for z in row] if edge else row

# Each parameter range is split at a rational point. (k,p/q) is one half.
domains=[
 ('J','S','df',38,1000),('J','R','de',374,10000),('J','V','ef',38,1000),
 ('H','V','ab',1,4),('H','Q','ac',1,4),('H','P','cb',31,100)]
def endpoint_grid(arc,anchor,mid,k,p,q):
    n=8  # normal component degrees 6,5,4; coordinates of moving vertices: 2,3,4.
    samples=[]
    for x in range(n+1):
        data=[limit_coeff(arc,anchor,mid,x*q*(n-i)+p*i,n*q) for i in range(n+1)]
        samples.append(bern(data))
    return [transform(rem(n,k),list(rows)) for rows in zip(*samples)]
def limit_zeros(arc,anchor,k,mid,edge):
    # Give the same color only to zeros whose connecting segment is allowed.
    v=list("OQRSOQRS")
    s=1 if arc=='H' else 2
    v[4+s if mid&1 else 0]='x'
    v[s if mid&2 else 4]='y'
    if edge:v[edge[0]]='V' if edge[0] in (1,5) else 'P'
    allowed={'x','y',anchor}
    if k:allowed.update(K for A,K,e,_,_ in domains if A==arc and k in e)
    return {i:(t if t=='S' else i) for i,t in enumerate(v) if t in allowed}
def verify_limit(arc,anchor,k,p,q):
    total=Counter()
    for mid in range(4):
        grid=endpoint_grid(arc,anchor,mid,k,p,q)
        for edge in cuts_first(arc,mid):
            for j,row in enumerate(grid):
                win=limit_zeros(arc,anchor,k if not j else None,mid,edge) if j in (0,8) else None
                try:total+=check_rows(split(row,edge),k,win,arc)
                except Exception:
                    print("failed",arc,anchor,k,p,q,mid,edge,j,flush=True)
                    raise
    print(arc,anchor,k,p,q,'leaves',sum(total.values()),'max depth',max(total),flush=True)
    return total

def verify_flats():
    for abc in [(8,-48,0),(1,-6,0),(-1,26,-1)]:
        c=flat_coeff(abc)
        total=Counter()
        for i,j in [(1,5),(5,1)]:
            for x,y in [(0,4),(4,0)]:
                v=list("OQRSOQRS")
                v[i]='V'
                v[x]='P'
                names={(8,-48,0):'OPS',(1,-6,0):'PVS',(-1,26,-1):'QRV'}[abc]
                win={r:('S' if t=='S' else 'OP' if 'O' in names and t in 'OP' else r)
                     for r,t in enumerate(v) if t in names}
                total+=check_rows([child(child(c,i,j),x,y)],None,win)
        print('flat',abc,'leaves',sum(total.values()),'max depth',max(total),flush=True)
def verify_normals():
    for arc,anchor,ends,p,q in domains:
        # Positive W coefficient on the enclosing interval, in the Bernstein basis
        n=4
        l,r=cuts[ends[0]][1],cuts[ends[1]][2]
        assert l* q<1000*p<r*q and bands[ends[0]][1]<R(p,q)<bands[ends[1]][0]
        d=10000
        z=[supporting_normal(arc,anchor,int(10*(l*(n-i)+r*i)),d*n)[2] for i in range(n+1)]
        assert min(v[0] for v in bern([[v] for v in z]))>0
        for k in ends:
            other,=[K for a,K,e,_,_ in domains if a==arc and K!=anchor and k in e]
            diff=[x-y for x,y in zip(anchors[other],anchors[anchor])]
            values=[[sum(x*y for x,y in zip(supporting_normal(arc,anchor,i,1),diff))] for i in range(7)]
            assert not any(t[0] for t in transform(rem(6,k),values))
    print('six normal signs and endpoint incidence OK, root brackets certified',flush=True)

def finite_coeff(arc,mid,t,u,d,z,alpha):
    # Expose the point at t/u. alpha=(a,b,c) means (a*t/u+b)/c.
    v,grad=tangent(arc,t,u,d,z)
    a0,b0,c0=alpha
    p,r=a0*t+b0*u,c0*u
    a,b,c=p*grad[1],-r*grad[2]-p*grad[0],r*grad[1]
    assert c>0
    e=a*v[0]+b*v[1]+c*v[2]
    def evaluate(Q):
        A,B,W=coordinates(Q,d,z)
        return (3*u)**4*(a*A+b*B+c*W)-e*Q[-1]**4
    return polar(vertices(arc,mid,t,u),evaluate)

def verify_finite(arc,lo,hi,den,threshold,alpha):
    # Affine alpha; degrees <=6 in t/u and <=2 in eta.
    n=6
    total=Counter()
    for mid in range(4):
        tables=[]
        for j in range(3):
            tables.append(bern([finite_coeff(arc,mid,lo*(n-i)+hi*i,n*den,j,2*threshold,alpha)
                                for i in range(n+1)]))
        k=1 if arc=='H' else 2
        win={4+k if mid&1 else 0,k if mid&2 else 4}
        for edge in cuts_first(arc,mid):
            for i,rows in enumerate(zip(*tables)):
                for j,co in enumerate(bern(rows)):
                    try:total+=check_rows(split([co],edge),None,win)
                    except Exception:
                        print("failed",arc,lo,hi,den,threshold,alpha,mid,edge,i,j,flush=True)
                        raise
    print('exposed',arc,lo,hi,den,threshold,alpha,'leaves',sum(total.values()),'max depth',max(total),flush=True)
    return total

def equality_tests():
    # On the other curve use bivariate Bernstein coefficients, on a rational
    # rectangle containing both parameter ranges. On the same curve the
    # univariate leading and cubic terms are positive, so two positive
    # double roots are impossible.
    pts=dict(anchors,O=(1296,432,1296))
    for arc,anchor,ends,p,q in domains:
        a,b=cuts[ends[0]][1],cuts[ends[1]][2]
        tmin,tmax=int(a*10),int(b*10)
        other,l,r=('H',196,329) if arc=='J' else ('J',37,39)
        n,m=6,4
        for j in range(8):
            Ns=[supporting_normal(arc,anchor,8*n*tmin+(tmax-tmin)*(n*j+i),8*n*10000)
                for i in range(n+1)]
            assert min(y+z for x,y,z in bern(Ns))>0  # beta > -1
            table=[]
            for i in range(m+1):
                v=vertices(other,0,l*m+(r-l)*i,m*1000)[0]
                diff=[432*x-y*v[-1]**4 for x,y in zip(coordinates(v),pts[anchor])]
                table.append([sum(x*y for x,y in zip(N,diff)) for N in Ns])
            for z in bern(table):
                assert all(x[0]>0 for x in bern([[u] for u in z])),(arc,anchor,j)
        # In the generator set, the only other equalities with an anchor
        # occur at the indicated junctions. The projected triangles are
        # nondegenerate. Check both on the exact algebraic endpoints.
        for k in ends:
            second,=[K for A,K,e,_,_ in domains if A==arc and K!=anchor and k in e]
            sample=[]
            for x in range(n+1):
                normals=[supporting_normal(arc,anchor,x*q*(n-i)+p*i,n*q) for i in range(n+1)]
                sample.append(bern(normals))
            for i,z in enumerate(zip(*sample)):
                rr=transform(rem(n,k),z)
                for K,v in pts.items():
                    diff=[a-b for a,b in zip(v,pts[anchor])]
                    sg=signs([[sum(x*y for x,y in zip(row,diff))] for row in rr],k)
                    assert sg==[0 if K==anchor or (i==0 and K==second) else 1],(arc,anchor,k,i,K)
            A,B,C=pts[anchor]
            D,E,F=pts[second]
            det=[]
            for i in range(4):
                v=vertices(arc,0,i,1)[0]
                x,y,z=coordinates(v)
                det.append([(432*x-A*81)*(E-B)-(432*y-B*81)*(D-A)])
            assert signs(transform(rem(3,k),det),k)!=[0]
    for arc,ends in [('H','ab'),('J','df')]:
        for k in ends:
            a,b=[(A,K) in flip for A,K,e,_,_ in domains if A==arc and k in e]
            assert a!=b
    print('all contacts in the generating set and four nonexposed endpoints verified',flush=True)

def critical_inequalities(K,x,y,z):
    # x/z = alpha, y/z = beta. Remove only positive factors.
    return {
     'S':[x],
     'P':[-4*x-y],
     'Q':[-x,2*z+2*x+y],
     'R':[-4*z-18*x+3*y,6*x+y],
     'V':[z-4*x,z+4*x,z+8*x+2*y]
     }[K]

def arc_inequalities(arc,t,x,y,z):
    s=1-t
    if arc=='H':
        C=2*x+s*y+z*(2*s*s-4*t*t)
        D=4*x+3*t*y+z*(6*t*t+12*t-2)
        return [z*(s*s-4*t*t)-2*x-t*y, 2*t*t*z-x,C,D]
    C=x+s*y/6-2*t*t*z
    D=10*x/3+(28*t-1)*y/9+(384*t*t+96*t-12)*z/27
    return [z*(4*s*s/9-4*t*t)-2*x-t*y,
            z*(2*t*t-2*s*s/9)-x+y*s/6,C,D,8*C-6*D]

def interval_sign(fun,l,r,n):
    return all(x>0 for row in bern([fun((l*(n-i)+r*i)/n) for i in range(n+1)]) for x in row)

def check_local():
    for x,y,keys in [(8,-48,'PS'),(1,-6,'PVS'),(-1,26,'QRV')]:
        for k in keys:assert min(critical_inequalities(k,x,y,8))>0
    for arc,K,ends,p,q in domains:
        t0=R(cuts[ends[0]][1],1000)
        t1=R(cuts[ends[1]][2],1000)
        def local(t):
            x,y,z=supporting_normal(arc,K,t,R(1))
            return critical_inequalities(K,x,y,z)+arc_inequalities(arc,t,x,y,z)
        for i in range(16):
            a=t0+(t1-t0)*i/16
            b=t0+(t1-t0)*(i+1)/16
            assert interval_sign(local,a,b,6),(arc,K,a,b)
    # Sign change for the E1/E2 imbalance. Verify the rational functions
    # as polynomial identities by more samples than their degrees.
    def h(t):return 16*t**6+16*t**4-112*t**3+109*t*t-24*t+1
    def dh(t):return 96*t**5+64*t**3-336*t*t+218*t-24
    def qh(t):return t**4-t*t-8*t+2
    assert h(R(2373,10000))<0<h(R(2374,10000))
    assert interval_sign(lambda t:[dh(t)],R(196,1000),R(329,1000),5)
    assert interval_sign(lambda t:[qh(t)],R(196,1000),R(238,1000),4)
    for i in range(13):
        t=R(i,13)
        for K in ('Q','V'):
            x,y,z=supporting_normal('H',K,t,R(1))
            C,D=arc_inequalities('H',t,x,y,z)[2:]
            if K=='Q':assert (D-C)*2*t*(t-1)==z*qh(t)
            else:assert (D-C)*4*t*t*(8*t*t-8*t+3)==z*h(t)
    print("strict derivatives, quadratic terms and rounding inequalities OK",flush=True)


def check_projection():
    pts=dict(anchors,O=(1296,432,1296))
    def determinant(x,y,z):
        return (y[0]-x[0])*(z[1]-x[1])-(y[1]-x[1])*(z[0]-x[0])
    for a,b in zip('OQRS','QRSO'):
        assert determinant(pts[a],pts[b],pts['V'])<0
        for arc,l,r in [('H',190,340),('J',35,41)]:
            def interior(t):
                v=coordinates(vertices(arc,0,t,R(1))[0])
                return [-determinant(pts[a],pts[b],[x*R(432,81) for x in v])]
            assert interval_sign(interior,R(l,1000),R(r,1000),3),(a,b,arc)
    for i,j,k in combinations('OPQRS',3):
        val=determinant(pts[i],pts[j],pts[k])
        assert val==0 if i+j+k=='OPQ' else val<0
    # The raw tangent denominator is negative at the lower alpha boundary.
    assert flip=={('H','Q'),('H','P'),('J','R'),('J','V')}
    assert interval_sign(lambda t:[3*t*t-(4*t-1)**2],R(196,1000),R(329,1000),2)
    def br_g():
        a,b=R(2373,10000),R(2374,10000)
        for _ in range(70):
            t=(a+b)/2
            if 16*t**6+16*t**4-112*t**3+109*t*t-24*t+1<0:a=t
            else:b=t
        return a,b
    g0,g1=br_g()
    a,b,d,f=[bands[h] for h in 'abdf']
    lo=b[0]-(a[1]+g1)/2+(f[0]-d[1])/3
    hi=b[1]-(a[0]+g0)/2+(f[1]-d[0])/3
    assert R(112412951668,10**12)<lo<hi<R(112412951669,10**12)
    print('projection, normal directions, parity threshold and kappa in (0.112412951668, 0.112412951669) OK',flush=True)

def main():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    verify_normals()
    equality_tests()
    check_local()
    check_projection()
    verify_flats()
    for arc,anchor,ends,p,q in domains:
        for k in ends:verify_limit(arc,anchor,k,p,q)
    for args in [('H',20,30,100,2048,(0,-1,8)),
                 ('H',30,32,100,2048,(240,-77,40)),
                 ('J',375,385,10000,8192,(0,1,8))]:
        verify_finite(*args)
    print('All supporting inequalities and the listed equality checks passed.')

if __name__=='__main__':main()
