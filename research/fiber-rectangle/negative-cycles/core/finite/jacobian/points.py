"""All finite points with T nonzero, over F_41 and its quadratic extension.

The two tables of indices are evaluated by modular matrix products.
Inside this file a pair (a,b) denotes a+b*w for w^2=3.
"""
from flint import nmod_mat
from math import comb
from polar import table

P = 41
Q = P*P


def mul(x,y):
    a,b = x
    c,d = y
    return (a*c+3*b*d)%P, (a*d+b*c)%P


def powers(z,n):
    v = [(1,0)]
    while len(v) < n:
        v.append(mul(v[-1],z))
    return v


def vandermonde(n):
    v = [powers((i%P, i//P), n) for i in range(Q)]
    return [nmod_mat([[r[k] for r in row] for row in v], P) for k in (0,1)]


def roots(T,Y,Z):
    a,b = (m*Z for m in T)
    c,d = (m.transpose() for m in Y)
    u,v = a*c+3*(b*d), a*d+b*c
    return {(i,j) for i in range(1,Q) for j in range(Q) if not u[i,j] and not v[i,j]}


def stat(z):
    return sum(i<P and j<P for i,j in z), len(z)


def local(i,j,A):
    # Coefficients of powers (T-t)^h (Y-y)^k at a node, h+k<=2
    a,b = powers((i%P,i//P),len(A)), powers((j%P,j//P),len(A[0]))
    def part(h,k):
        c,d = 0,0
        for r in range(h,len(A)):
            for s in range(k,len(A[0])):
                if not A[r][s]:
                    continue
                m = comb(r,h)*comb(s,k)*A[r][s]
                u,v = mul(a[r-h],b[s-k])
                c += m*u
                d += m*v
        return c%P,d%P
    assert all(part(h,k)==(0,0) for h,k in ((0,0),(1,0),(0,1)))
    l,m,n = part(2,0),part(1,1),part(0,2)
    w,z = mul(m,m), mul(l,n)
    D = ((w[0]-4*z[0])%P,(w[1]-4*z[1])%P)
    assert D!=(0,0)
    if max(i,j)<P:
        assert D[1]==0 and pow(D[0],20,P)==1
    else:
        assert pow((D[0]*D[0]-3*D[1]*D[1])%P,20,P)==1
    print('split node', (i%P,i//P), (j%P,j//P), 'discriminant',D)


def check():
    assert pow(3,20,P)==P-1
    A = table(P)
    T,Y = vandermonde(len(A)),vandermonde(len(A[0]))
    Z = nmod_mat(A,P)
    d = nmod_mat([[j*a%P for j,a in enumerate(row) if j]+[0] for row in A],P)
    full = roots(T,Y,Z)
    repeated = full & roots(T,Y,d)
    print('finite T nonzero',stat(full),'with P_Y zero',stat(repeated))
    assert stat(full)==(37,1719) and stat(repeated)==(2,4)
    for i,j in sorted(repeated):
        local(i,j,A)
    print('after normalization, finite T and Y, T nonzero',39,1723)


if __name__=='__main__':
    check()
