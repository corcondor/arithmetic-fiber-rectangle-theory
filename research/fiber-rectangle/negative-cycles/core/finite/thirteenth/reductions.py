"""Exact reduced interpolation by the independent triangular equation."""
from math import factorial
from pathlib import Path


def seed(p,m,M):
    # beta=(W^2 V' - V^2/2)/x, V=W W'. K=W^3/x^2.
    w=[0,1]
    v=[0]
    sq=[0,0]
    beta=[0]
    K=[0]
    half=(M+1)//2
    for j in range(1,m+1):
        if j>1:
            w.append(sum((1-2*i)*w[j-i]*v[i] for i in range(1,j))%M)
        sq.append(sum(w[j+1-i]*w[i] for i in range(1,j+1))%M)
        v.append((j+1)*half*sq[j+1]%M)
        beta.append(sum(2*i*v[i]*sq[j+2-i]-v[i]*v[j+1-i]
                        for i in range(1,j+1))*half%M)
        K.append(sum(sq[j+2-i]*w[i] for i in range(1,j+1))%M)
    return beta,K


def value(p,r,k,d,e,t):
    m=r+p*(e+k*t)
    assert m<p*p
    q=m//p
    M=p**(1+q-t)
    beta,K=seed(p,m,M)
    z=[1]
    for j in range(1,m):
        v=sum(p**((j-1)//p-i//p)*z[i]*K[j-i] for i in range(j))
        b=m-j
        z.append(v*2*b*b*(b+1)*pow(j if j%p else j//p,-1,M)%M)
    w=sum(p**(q-i//p)*z[i]*beta[m-i] for i in range(m))%M
    assert w%p**(q-t)==0
    sigma=2*r*r*(r+1)*d*pow(k,-1,p)%p
    return w//p**(q-t)*factorial(t)*pow(sigma,-t,p)%p


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    lines=Path(__file__).with_name('slopes.txt').read_text().splitlines()[1:]
    print('p r e polynomial (constant first), zeros modulo p')
    for row in lines:
        p,r,k,d,dd,N,L,C=map(int,row.split())
        if p>509:
            continue
        assert (L-k*N-k*dd*pow((k+1)*d,-1,p))%p==0
        for e in range(k):
            vals=[value(p,r,k,d,e,t) for t in range(e+1)]
            a=vals[0]
            if e==0:
                assert a==C
                continue
            c=(vals[2]-2*vals[1]+a)*pow(2,-1,p)%p if e==2 else 0
            b=(vals[1]-a-c)%p
            poly=[a,b,c][:e+1]
            assert poly[-1]==C*pow(L,e,p)*pow(factorial(e),-1,p)%p
            roots=[i for i in range(p) if not (a+b*i+c*i*i)%p]
            print(p,r,e,poly,roots)


if __name__=='__main__':
    main()
