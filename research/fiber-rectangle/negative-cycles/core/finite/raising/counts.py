"""Exact dimension and interpolation checks with no packages."""
from collections import defaultdict
from itertools import permutations,product
from math import comb, factorial
if not __debug__:raise RuntimeError('Enable asserts.')

def dims(t):
    # log of (1-x^2)/(1-x^2-x^3), after logarithmic differentiation
    a=[3,0,2]
    d=[0]*(t+1)
    for i in range(3,t+1):
        a.append(a[i-2]+a[i-3])
        c=a[i]-2*(i%2==0)-sum(j*d[j]for j in range(3,i)if i%j==0)
        assert c%i==0
        d[i]=c//i
    return d

def counts(t,paired):
    a=[0]*(t+1)
    for i in range(1,t+1):
        for j in range(i,t+1,i):
            a[j]+=i*(1+i//2 if paired else 1)
    v=[1]
    for i in range(1,t+1):
        u=sum(a[j]*v[i-j]for j in range(1,i+1))
        assert u%i==0
        v.append(u//i)
    for i in range(1,t+1):v[i]+=v[i-1]
    return v

def cap(weight,j,b):
    return (j+1)*b[weight+2*(weight//2)-3+6*j]

def ordinary(t):
    # Euler's pentagonal recurrence, then cumulative sums
    a=[1]
    shifts=[]
    k=1
    while k*(3*k-1)<=2*t:
        for j in (k*(3*k-1)//2,k*(3*k+1)//2):
            shifts.append((j,(-1)**(k+1)))
        k+=1
    for i in range(1,t+1):
        v=0
        for j,b in shifts:
            if j>i:break
            v+=a[i-j]*b
        a.append(v)
    for i in range(1,t+1):a[i]+=a[i-1]
    assert a[:201]==counts(200,False)
    return a

def bounds():
    d=dims(1536);p=ordinary(31000);b=counts(4600,True)
    print('first weight forced below full dimension by paired bound',
          next(w for w in range(3,len(d))if cap(w,0,b)<d[w]))
    for w in (12,27,48,64,128,256,512,768,900,1024,1536):
        c=cap(w,0,b)
        j=next((i for i in range((len(b)-w-2*(w//2)+2)//6+1)if cap(w,i,b)>=d[w]),None)
        k=next((i for i in range(len(p))if (w//2)*p[i]>=d[w]),None)
        print(w,'dimensions',d[w],'paired',c,'first unexcluded levels',j,k,'universal grid', (w//2-1)*(w-w//2))
    return d

def permutation_test():
    for r in range(1,8):
        n=[(j+1)**2+2 for j in range(r)]
        # All reference orders when r<=5; one order (renaming coordinates) suffices.
        orders=list(permutations(range(r)))
        refs=orders if r<=5 else orders[:1]
        for ref in refs:
            for order in orders:
                partial=[0]*r
                c=0
                for i in order:
                    partial[i]=c;c+=n[i]
                c=0;value=1
                for j in range(r-1):
                    for i in ref[j+1:]:
                        value*=partial[i]-c
                    c+=n[ref[j]]
                assert bool(value)==(order==ref)
        print('selector',r,'degree',comb(r,2),'checks',len(refs)*factorial(r))

if __name__=='__main__':
    bounds()
    permutation_test()
