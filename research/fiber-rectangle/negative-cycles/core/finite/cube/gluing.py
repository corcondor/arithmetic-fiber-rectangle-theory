"""Arithmetic of the two quotient lattices, the gluing graphs and field tests."""
from itertools import product
from math import gcd

I=(1,0,0,1)
O=(0,0,0,0)
J=(0,-1,1,0)
def m(X,Y,p=0):
    a,b,c,d=X
    e,f,g,h=Y
    z=(a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
    return mod(z,p) if p else z

def det(X):return X[0]*X[3]-X[1]*X[2]
def tr(X):return X[0]+X[3]
def tp(X):return X[0],X[2],X[1],X[3]
def sc(a,X):return tuple(a*x for x in X)
def add(X,Y):return tuple(x+y for x,y in zip(X,Y))
def mod(X,p):return tuple(x%p for x in X)
def inv(X,p):
    a,b,c,d=X
    return mod(sc(pow(det(X),-1,p),(d,-b,-c,a)),p)

B=(1,1,1,-1)
H=(2,-1,-1,2)
C=(0,-1,1,-1)
assert m(m(tp(B),H),B)==(2,0,0,6)
assert m(C,m(C,C))==I and m(m(tp(C),H),C)==H
assert m(m(B,(-1,3,-1,-1)),B)==sc(4,C)
assert det(H)==3 and mod(m(H,(1,0,-1,0)),3)==O
assert mod(m(C,(1,0,-1,0)),3)==mod((1,0,-1,0),3)
print('product rotation',C,'polarization',H)

# Preservation of (x, i*x) in (Z[i]/2)^2 by rational integral matrices.
order=[]
for X in product(range(2),repeat=4):
    a,b,c,d=X
    same=all((c*u+d*v)%2==(a*v+b*u)%2 and
             (c*v+d*u)%2==(a*u+b*v)%2 for u,v in product(range(2),repeat=2))
    assert same==(a==d and b==c)
    if same:order.append(X)
rank1=[X for X in order if not det(X)%2]
assert rank1==[O,(1,1,1,1)]
assert all(mod(add(add(X,Y),Z),2)!=I for X,Y,Z in product(rank1,repeat=3))
print('possible compressed reductions of rank at most one',rank1)

def act(X,v):
    a,b,c,d=X
    x,y=v
    return ((a*x+b*y)%3,(c*x+d*y)%3)

def neg(v):return mod(sc(-1,v),3)
def plus(v,w):return mod(add(v,w),3)
Vs=list(product(range(3),repeat=2))
z3=(0,0)
anti=[]
twos=[]
for X in product(range(3),repeat=4):
    if det(X)%3==1 and m(X,J,3)==neg(m(J,X,3)):anti.append(X)
    if det(X)%3==2 and m(X,J,3)==m(J,X,3):twos.append(X)
assert len(anti)==len(twos)==4
for g in anti:
    assert m(g,g,3)==neg(I)
    # The graph meets no nonzero line with rational direction mod 3.
    assert all(act(g,v) not in (v,neg(v)) for v in Vs if v!=z3)
    for a,b in product(range(3),repeat=2):
        if a or b:assert all((v,act(g,v))!=(mod(sc(a,w),3),mod(sc(b,w),3))
                             for v in Vs[1:] for w in Vs)
    for h in twos:
        r=m(inv(h,3),g,3)
        assert m(r,r,3)==I and tr(r)%3==0
        xp=[v for v in Vs if act(r,v)==v]
        xm=[v for v in Vs if act(r,v)==neg(v)]
        assert len(xp)==len(xm)==3
        ht=mod(sc(2,inv(h,3)),3)
        def N(v,w):
            return plus(v,neg(act(ht,w))),plus(act(h,v),neg(w))
        assert all(N(*N(v,w))==(neg(v),neg(w)) for v,w in product(Vs,repeat=2))
        assert {N(v,act(h,w)) for v,w in product(xp,xm)}=={(v,act(g,v)) for v in Vs}
print('all graphs',len(anti),'degree-two identifications',len(twos),
      'diagonalizations',len(anti)*len(twos))

# The two Frobenius roots have ratio a primitive fourth root up to conjugacy.
def times(x,y):
    a,b=x
    c,d=y
    return (a*c-b*d,a*d+b*c)
def power(x,n):
    r=(1,0)
    for _ in range(n):r=times(r,x)
    return r
u=(-5,4)
v=(4,5)
assert times((0,-1),u)==v
for n in range(1,257):
    t=2*power(u,n)[0]
    b=2*power(v,n)[0]
    assert (t==b)==(n%4==0)
    g=gcd(4,41**n-1)
    assert (pow(481*481*pow(12,-1,41),(41**n-1)//g,41)==1)==(n%4==0)
    if n<=8:print('degree',n,'twisted first trace',t,'second trace',b,'full product',t==b)
print('checked exponents through 256')
