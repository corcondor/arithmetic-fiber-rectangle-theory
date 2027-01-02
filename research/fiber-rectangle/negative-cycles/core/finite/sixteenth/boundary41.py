"""Check the first Newton boundary directly with 41st finite differences.
Run python3 -B boundary41.py with no additional dependencies.
"""
from math import comb, factorial
from slopes41 import p,f,seed

def check(r,T):
    m=r+p*(1+2*T)
    assert T in (19,20)
    vf=[0];unit=[1]
    for j in range(1,m):
        a=j
        h=0
        while a%p==0:a//=p;h+=1
        vf.append(vf[-1]+h)
        unit.append(a)
    loss=vf[-1]-T
    mod=p**(loss+21)
    beta,K=seed(p,m,mod)
    coeff=[0]+[f(m-j)*pow(unit[j],-1,mod)%mod for j in range(1,m)]
    C,D,sigma={22:(29,15,34),38:(1,11,22)}[r]
    def sample(V):
        t=1+p*V
        powers=[1]
        for j in range(1,m):powers.append(powers[-1]*t%mod)
        k=[0]+[K[j]*powers[j-1]%mod for j in range(1,m+1)]
        b=[0]+[beta[j]*powers[j-1]%mod for j in range(1,m+1)]
        z=[1]
        for j in range(1,m):
            jth=coeff[j]*sum(x*k[j-i] for i,x in enumerate(z))%mod
            if vf[j]>vf[j-1]:
                factor=p**(vf[j]-vf[j-1])
                z=[x*factor%mod for x in z]
            z.append(jth)
        v=sum(x*b[m-i] for i,x in enumerate(z))%mod
        assert v%p**loss==0
        return v//p**loss*factorial(T)*pow(sigma,-T,p**21)%p**21
    diff=sum((-1)**(p-i)*comb(p,i)*sample(i) for i in range(p+1))%p**21
    assert diff%p**20==0
    actual=diff//p**20*pow(factorial(p-1),-1,p)%p
    falling=1
    for i in range(20):falling=falling*(T-i)%p
    expected=-C*D*falling*pow(sigma,-20,p)%p
    assert actual==expected and bool(actual)==(T==20)
    print('r T m normalized coefficient [V^41]/41^19',r,T,m,actual,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    for r in (22,38):
        for T in (19,20):check(r,T)
