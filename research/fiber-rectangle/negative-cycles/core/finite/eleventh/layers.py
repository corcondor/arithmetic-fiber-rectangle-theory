"""First and second ghost differences for the original Lie word (Python 3.10+)."""
from fractions import Fraction
from math import factorial

def f(n):
    return 2*n*n*(n+1)

def kernel(n):
    """Exact integer series for W, B=(W d/dx)^3 W and K=W^3/x^2."""
    w, v = ([0]*(n+1) for _ in range(2))
    w[1] = 1
    for j in range(1,n+1):
        if j>1:
            w[j] = sum(w[j-i]*(1-2*i)*v[i] for i in range(1,j))
        v[j] = sum(i*w[i]*w[j+1-i] for i in range(1,j+1))
    b = v
    for _ in range(2):
        b = [sum(i*b[i]*w[j+1-i] for i in range(1,j+1)) for j in range(n+1)]
    w2 = [sum(w[i]*w[j-i] for i in range(1,j)) for j in range(n+2)]
    k = [0]+[sum(w[i]*w2[j+2-i] for i in range(1,j+1)) for j in range(1,n+1)]
    return k, b

def U_series(m,k,p=None):
    """U = K (1 + phi_m(D+f(m)U) U). Coefficient index starts at zero."""
    n = len(k)-1
    u, v, w, g = ([0]*(n+1) for _ in range(4))
    g[0] = 1
    red = (lambda x:x) if p is None else (lambda x:x%p)
    for j in range(1,n+1):
        u[j] = red(sum(k[i]*g[j-i] for i in range(1,j+1)))
        v[j] = red(j*u[j]+f(m)*sum(u[i]*u[j-i] for i in range(1,j)))
        w[j] = red(j*v[j]+f(m)*sum(u[i]*v[j-i] for i in range(1,j)))
        g[j] = red(-2*((3*m*m+2*m)*u[j]-(3*m+1)*v[j]+w[j]))
    return u,g

def check_paths(k,b):
    """Compare the exact exponential with the reversed paths and matrix definition."""
    n = len(k)-1
    leading = b[:]
    for m in range(1,n+1):
        u,g = U_series(m,k)
        z, y = ([Fraction(1)] for _ in range(2))
        for d in range(1,n+1):
            z.append(f(m-d)*sum(k[d-i]*z[i] for i in range(d))/d)
            y.append(f(m)*sum(u[d-i]*y[i] for i in range(d))/d)
            assert z[d] == sum(g[d-i]*y[i] for i in range(d+1))
        sm = (m+1)*sum(z[m-i]*b[i]/(i+1) for i in range(1,m+1))
        assert factorial(m-1)*sm == leading[m]
        assert leading[m]
        leading = [(j-m)*leading[j]+2*(j+1)*sum(i*i*k[j-i]*leading[i]
                   for i in range(1,j)) for j in range(n+1)]
    print(f'Exact factorization through x^{n}, matrix/path equality and nonzeros for m=1..{n}')

def check_five(k):
    z=[1]
    for d in range(1,6):
        c=sum(k[d-i]*z[i] for i in range(d))%5
        if d<5:
            z.append(f(1-d)*c*pow(d,-1,5)%5)
    assert c!=0
    print(f'p=5, r=1, c_5={c}, lambda={-4*f(1)*c%5}')

def check_eleven(k):
    print('p=11. Columns: m U_1 U_11 delta_1 U_2 U_22 delta_2 k')
    for m in range(1,10):
        u,_=U_series(m,k,11)
        a,b=((u[11*j]-u[j])%11 for j in (1,2))
        assert bool(a)==(m!=6) and (a or b==6)
        print(m,u[1],u[11],a,u[2],u[22],b,1 if a else 2)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    k,b=kernel(55)
    check_paths(k,b)
    check_five(k)
    check_eleven(k)
