"""All finite fields left by the Hasse-Weil bound. The coordinate uses d=481 exactly."""
from collections import Counter
from math import isqrt
from itertools import product

def primes(n):
    return [p for p in range(5,n+1)
            if all(p%k for k in range(2,isqrt(p)+1))]

# If #C<=36 then q<=92, since (q-35)^2>36q for q>=93.
assert (93-35)**2>36*93 and 2*93-106>0 and 5**3>92
d=481
winners=[]
for p in primes(92):
    if d%p==0 or p%4!=1:continue
    X=range(p)
    def roots(x):return [i for i in X if (i*i-x)%p==0]
    def div(a,b):return a*pow(b,-1,p)%p
    if roots(d):continue
    # Nonsquare d. The points above R=infinity and T=0 cannot be rational.
    pts={(r,h,t) for r in X for h in roots(div(r*r+4,d)) for t in roots(r**3+3*r)}
    def label(P):
        r,h,t=P
        assert t
        b=div((r*r+1)*h,t*t)
        assert (pow(t,4,p)*(d*b*b-1)-4)%p==0
        return b
    labels=Counter(map(label,pts))
    roots3={b for b in X if not (b**3+b)%p}
    assert len(roots3)==3
    # Independently take the off-diagonal fourth-power collisions.
    masks=Counter(div(x+y,x-y) for x,y in product(X,repeat=2)
                  if x!=y and (x**4-y**4)%p==0)
    assert masks==Counter({b:p-1 for b in roots3})
    if set(labels)==roots3:winners.append(p)
    print('field',p,'points',len(pts),'labels and multiplicities',*sorted(labels.items()),
          'targets',*sorted(roots3))
    if p!=41:continue
    i,u=9,19
    assert (i*i+1)%p==0 and (u*u+3*d)%p==0
    def deck(P):
        r,h,t=P
        return div(-r+u*h,2),div(-d*h+u*r,2*d),t
    def cm(P):
        r,h,t=P
        return -r%p,-h%p,i*t%p
    def turn(P):return cm(deck(P))
    def cycle(P):
        c=[]
        while P not in c:
            assert P in pts and deck(cm(P))==cm(deck(P))
            c.append(P)
            P=turn(P)
        assert P==c[0] and len(c)==12 and len(set(map(label,c)))==1
        return tuple(c)
    for b in sorted(labels):
        c=cycle(min(P for P in pts if label(P)==b))
        assert set(c)=={P for P in pts if label(P)==b}
        print('orbit',b,*c)
    # In the split fibre x=h+y,z=h-y let h=b*y.
    # All three off-diagonal phases are trivial on the twists.
    assert all((pow((b+1)*y,4,p)-pow((b-1)*y,4,p))%p==0
               for b in labels for y in range(1,p))
    assert i==pow(3,2,p)
    # Effect of replacing the coordinate square root by a scalar.
    keep=[r for r in range(1,p) if {div(x,r) for x in labels}==roots3]
    assert keep==[1,40]
print('fields with the three required slopes',winners)
assert winners==[41]
