"""The exceptional residue m=6 mod 11, Python 3.10+. Run with assertions."""
from math import comb, factorial
from pathlib import Path
import sys
from layers import f, U_series, kernel

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'sixth'))
from lift import ordinary

p=11
digits=8
power=p**digits

def valuation(n):
    assert n
    v=0
    while n%p==0:
        n//=p
        v+=1
    return v

def unit_tests():
    K,B=kernel(11)
    for m in range(1,10):
        z=[1]
        for d in range(1,12):
            c=sum(K[d-i]*z[i] for i in range(d))%p
            if d<p:
                z.append(f(m-d)*c*pow(d,-1,p)%p)
        s=(m+1)*sum(z[m-i]*B[i]*pow(i+1,-1,p) for i in range(1,m+1))%p
        assert s and bool(c)==(m!=6)
        print('m',m,'S_m',s,'c_11',c)

def loss(r,q):
    return valuation(factorial(r+22*q-1))-q-valuation(factorial(q))

def data(n,precision):
    guard=1
    while guard<=n+1:
        guard*=p
    B,K=ordinary(n,precision*guard)
    beta=[0]
    for i,b in enumerate(B,1):
        h=p**valuation(i+1)
        assert b%h==0
        beta.append((b//h)*pow((i+1)//h,-1,precision)%precision)
    return [0]+[k%precision for k in K],beta

def interpoland(r,q,K,beta):
    m=r+22*q
    a=loss(r,q)
    assert a>=0
    modulus=power*p**a
    k=[x%modulus for x in K[:max(m+1,23)]]
    # Compute d! z_d using Horner for successive falling factorials.
    w=[1]
    for d in range(1,m):
        v=0
        for i in range(d):
            v=(i*v+k[d-i]*w[i])%modulus
        w.append(v*f(m-d)%modulus)
    v=0
    for i in range(m):
        v=(i*v+w[i]*beta[m-i])%modulus
    assert v%p**a==0
    num=factorial(q)*p**q
    den=factorial(m-1)
    num//=p**valuation(num)
    den//=p**valuation(den)
    ur,_=U_series(r,k[:23],power)
    um,_=U_series(m,k[:23],power)
    sigma=(f(m)*um[22]-f(r)*ur[2])*pow(2,-1,power)%power
    assert sigma%p
    return (v//p**a)*num*pow(den*pow(sigma,q,power),-1,power)%power

def main():
    unit_tests()
    # For j>=n the bound j/10 - 17/30 + v_11(j!) is >digits-1.
    n=1
    while 3*n-17+30*valuation(factorial(n))<=30*(digits-1):
        n+=1
    print('number of interpolation samples',n,'target digits',digits)
    precision=power*p**max(loss(17,q) for q in range(n))
    K,beta=data(17+22*(n-1),precision)
    for r in (6,17):
        a,b=[interpoland(r,q,K,beta)%p for q in range(2)]
        print('r',r,'F(0), F(1), slope modulo 11',a,b,(b-a)%p)
        assert a and bool((b-a)%p)==(r==17)
    y=[interpoland(17,q,K,beta) for q in range(n)]
    diff=[]
    while y:
        diff.append(y[0])
        y=[(b-a)%power for a,b in zip(y,y[1:])]
    for i,d in enumerate(diff):
        assert not d or 30*valuation(d)>=3*i-17+30*valuation(factorial(i))
    def evaluate(q):
        return sum(d*comb(q,i) for i,d in enumerate(diff))%power
    root=0
    for j in range(digits):
        candidates=[root+i*p**j for i in range(p) if evaluate(root+i*p**j)%p**(j+1)==0]
        assert len(candidates)==1
        root=candidates[0]
        if j==0:
            assert root==3
        print('digits',j+1,'q',root,'mod',p**(j+1),'m',17+22*root,'mod',22*p**(j+1))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
