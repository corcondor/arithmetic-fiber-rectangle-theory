"""Tree/Stirling congruences and the mod-41 example. Standard library."""
from check import recurrence
from math import factorial,comb,gcd
from functools import cache

@cache
def S(n,k):
    if k<0 or n<k: return 0
    if n==0: return int(k==0)
    return S(n-1,k-1)+k*S(n-1,k)

def run():
    count=0
    for a in (3,5,7,9,11,13,17,21,31,41,61):
        d=a-1
        g=[0,1]
        mod=0
        for m in range(2,15):
            mod=gcd(mod,m**d-1)
            if mod==1: break
            g.append(sum(2*comb(m-2,i-1)*i**d*(2*(m-i)-(d+2)*i)
                         *g[i]*g[m-i] for i in range(1,m)))
            assert (g[m]-(-2*d)**(m-1)*m**(m-2))%mod==0
            for b in (3,5,7,9,11,13,21):
                expected=(-2*d)**(m-1)*factorial(m-1)*S(m+b-2,m)
                assert (recurrence(a,b,m)[m-1]-expected)%mod==0
                count+=1
    print('Cayley and Stirling congruences (nontrivial modulus):',count)
    for p in (5,7,11,13,17,19,23):
        r=recurrence(p,3,p-1)
        for m in range(2,p-1):
            assert r[m-1]%p==2**(m-1)*factorial(m-1)*comb(m+1,2)%p!=0
        assert r[-1]%p==0
    print('Prime simultaneous nonvanishing examples PASS')
    vals=[recurrence(9,2*n+1,3)[-1] for n in range(44)]
    R=[x-2*y+z for x,y,z in zip(vals,vals[1:],vals[2:])]
    for n,u in enumerate(R):assert u%41==(9*4**n-3*9**n)%41!=0
    assert pow(3,20,41)==40
    print('R mod 41 first 8:',[u%41 for u in R[:8]])
    for p in (17,41,769):
        pts=1+sum((y*y-x**3+x)%p==0 for x in range(p) for y in range(p))
        print('p, cardinality of y^2=x^3-x, trace:',p,pts,p+1-pts)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    run()
