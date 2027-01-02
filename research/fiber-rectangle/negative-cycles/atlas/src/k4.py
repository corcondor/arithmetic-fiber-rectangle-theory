"""Negative cycle vectors of K_{4,n}. Python >= 3.10, standard library only.

python k4.py 20                 # exact vertices, realizing column counts and facets
python k4.py 8 --vectors        # all distinct attainable vectors, even interior ones

Columns with first sign + are (+,v_i) and (+,-v_i) for v_i in V.
All cycle counts refer to undirected simple cycles (without a marked origin).
"""
from argparse import ArgumentParser
from functools import lru_cache, reduce
from itertools import permutations
from math import gcd

V = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
ZERO = (0,0,0,0)
PERM = tuple(permutations((1,2,3)))


def balanced(s, k):
    q, r = divmod(s, k)
    return (q+1,)*r + (q,)*(k-r) + (0,)*(4-k)


def four(x):
    a,b,c,d = x
    r,s,t = a+b-c-d, a-b+c-d, a-b-c+d
    return (r*r,s*s,t*t), r*s*t


def moments(x,y):
    t,b = four(x)
    u,c = four(y)
    h = sum(x)-sum(y)
    i,j,k = (p-q-h for p,q in zip(t,u))
    return sum(t)+sum(u), b+c, i*j+j*k+k*i


def counts(x,y=ZERO):
    n = sum(x)+sum(y)
    A,B,W = moments(x,y)
    return ((3*n*n-A)//2,
            2*(n**3-3*n*n-B+A),
            (3*n*(n-1)*(n-2)*(n-3)-W+12*B-10*A+18*n)//2)


def transform(v,n):
    a,b,c = v
    return 2*a, 2*(n-2)*a-b, 2*(2*(n-2)*(n-3)*a-c)


def point(x,y=ZERO):
    return transform(counts(x,y),sum(x)+sum(y))


def special(n):
    """O,P,Q,R,S,T in the proof, given as pairs of count vectors."""
    assert n >= 4
    d = n//2
    q,r = divmod(n,4)
    # T: the best feasible imbalance in a 1-dimensional convex quadratic.
    t = min(((balanced(r+4*j,4),balanced(4*(q-j),4)) for j in range(q+1)),
            key=lambda w: moments(*w)[2])
    return dict(O=(balanced(n,1),ZERO), P=(balanced(n-d,1),balanced(d,1)),
                Q=(balanced(n,2),ZERO), R=(balanced(n,3),ZERO),
                S=(balanced(n,4),ZERO), T=t)


@lru_cache(None)
def parts(n,k=4):
    if k==1:
        return ((n,),)
    return tuple((n-j,)+w for j in range((k-1)*n//k+1)
                 for w in parts(j,k-1) if w[0]<=n-j)


def vectors(n):
    """Dictionary from each attainable NCV (padded by zeros) to one witness."""
    ans = {}
    for i in range(n//2+1):
        for x in parts(n-i):
            for y in parts(i):
                if i*2==n and x<y:
                    continue
                for a,b,c in PERM:
                    z = (y[0], y[a], y[b], y[c])
                    ans.setdefault(counts(x,z),(x,z))
    return ans


def gaps(n):
    """Sorted four-tuples with minimum 0, of total <= n."""
    for c in range(n//3+1):
        for b in range((n-3*c)//2+1):
            for a in range(n-3*c-2*b+1):
                yield (a+b+c,b+c,c,0)


def candidates(n):
    """At most three points per six gaps. No reliance on the cone theorem."""
    for pair in special(n).values():
        yield pair
    for x in gaps(n):
        X = sum(x)
        t,_ = four(x)
        for y in gaps(n-X):
            if x<y:
                continue
            m,r = divmod(n-X-sum(y),4)
            if r:
                continue
            u,_ = four(y)
            # h = X - sum(y) - 4m + 8j.  W has axis h=(sum(t)-sum(u))/3.
            j = (sum(t)-sum(u)-3*(X-sum(y)-4*m)+12)//24
            j = min(m,max(j,0))
            rev = (y[0], y[3], y[2], y[1])
            for p,z in ((0,y), (m,y), (j,rev)):
                yield tuple(a+p for a in x), tuple(b+m-p for b in z)


def cross(u,v):
    a,b,c=u
    d,e,f=v
    return b*f-c*e, c*d-a*f, a*e-b*d


def dot(u,v):
    return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]


def minus(u,v):
    return tuple(a-b for a,b in zip(u,v))


def det(u,v,w):
    return dot(cross(u,v),w)


def rawplane(a,b,c):
    z = cross(minus(b,a),minus(c,a))
    assert any(z)
    return z,dot(z,a)


def plane(a,b,c):
    z,_ = rawplane(a,b,c)
    g = reduce(gcd,z)
    assert g>0
    z = tuple(t//g for t in z)
    return z,dot(z,a)


def hull(n,pool=None):
    """Exact 3-D incremental convex hull. Input n>=4. Facets normal.v <= offset."""
    if n<4:
        raise ValueError("hull requires n>=4; use vectors for the lower dimensional cases")
    sp = special(n)
    seen = {counts(*sp[k]):sp[k] for k in "OQRS"}
    seed = list(seen)
    faces = {}
    for i in range(4):
        a,b,c = seed[:i]+seed[i+1:]
        z,d = rawplane(a,b,c)
        assert dot(z,seed[i]) != d
        if dot(z,seed[i])>d:
            a,b = b,a
        faces[a,b,c] = rawplane(a,b,c)
    for x,y in (candidates(n) if pool is None else pool):
        v = counts(x,y)
        gone = [tri for tri,(z,d) in faces.items() if dot(z,v)>d]
        if not gone:
            continue
        seen[v]=x,y
        horizon = set()
        for tri in gone:
            del faces[tri]
            a,b,c = tri
            for i,j in ((a,b),(b,c),(c,a)):
                if (j,i) in horizon:
                    horizon.remove((j,i))
                else:
                    horizon.add((i,j))
        for i,j in horizon:
            faces[i,j,v] = rawplane(i,j,v)
    planes = sorted({plane(*tri) for tri in faces})
    verts = {}
    for v in set(i for tri in faces for i in tri):
        active = [z for z,d in planes if dot(z,v)==d]
        # Two distinct active facets of a 3-D body cannot be parallel.
        if len(active)>=3 and any(det(active[0],active[1],t) for t in active[2:]):
            verts[v] = seen[v]
    assert all(dot(z,v)<=d for v in seen for z,d in planes)
    assert all(sum(dot(z,v)==d for v in verts)>=3 for z,d in planes)
    return dict(sorted(verts.items())), planes


def cli():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("n",type=int,nargs="+")
    parser.add_argument("--vectors",action="store_true")
    args=parser.parse_args()
    for n in args.n:
        if n<1:
            parser.error("n must be positive")
        if args.vectors or n<4:
            vs,ps = dict(sorted(vectors(n).items())),[]
            print("n =",n,"attainable vectors =",len(vs))
        else:
            vs,ps = hull(n)
            print("n =",n,"vertices =",len(vs),"facets =",len(ps))
        for v,(x,y) in vs.items():
            print(v,"   x =",x,"  y =",y)
        for z,d in ps:
            print(z,". b <=",d)


if __name__=="__main__":
    cli()
