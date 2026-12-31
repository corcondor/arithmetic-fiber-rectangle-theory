"""Exact tests of the marked cubic, Hodge metric, descent and the prime of order four."""
from fractions import Fraction as Q
from math import isqrt

def mul(a,b):
    A,B,C,D=a
    E,F,G,H=b
    return (A*E+B*G,A*F+B*H,C*E+D*G,C*F+D*H)

def tr(a):
    return a[0]+a[3]

def det(a):
    return a[0]*a[3]-a[1]*a[2]

def transpose(a):
    return (a[0],a[2],a[1],a[3])

def scale(x,a):
    return tuple(x*y for y in a)

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def mod(a,m):
    return tuple(x.numerator*pow(x.denominator,-1,m)%m for x in a)

def inv(a):
    return scale(Q(1,det(a)),(a[3],-a[1],-a[2],a[0]))

I=(1,0,0,1)
A=(5,Q(1,24),Q(-195,2),Q(1,8))
D=add(scale(16,A),scale(-41,I))
d=481
J=(0,1,d,0)
P=(Q(2,3),0,-39,1)
assert mul(D,D)==scale(d,I)
assert mul(D,P)==mul(P,J)
assert tr(A)*192==984 and det(A)==Q(75,16)
assert 3072*det(add(I,scale(-1,A)))==1728
B=mul(transpose(inv(P)),mul((d,0,0,1),inv(P)))
G=scale(2,B)
assert G==(9009,117,117,2)
assert mul(transpose(A),G)==mul(G,A)
assert det(G)==9*d and G[0]>0
assert mul(transpose(P),mul(G,P))==(2*d,0,0,2)
# H = D/sqrt(d) has eigenvalues +/-1. The input e_2 has mean zero.
assert mul(G,D)[3]==0 and mul(transpose(D),mul(G,D))==scale(d,G)
print('trace and determinant',tr(A),det(A),'L3',int(3072*det(add(I,scale(-1,A)))))
print('Hodge Gram matrix',tuple(map(int,G)),'det',int(det(G)))
assert add(scale(27,mul(A,A)),I)==scale(Q(41,16),add(scale(54,A),scale(-49,I)))
for p in range(5,511):
    if any(p%t==0 for t in range(2,isqrt(p)+1)):
        continue
    solutions=[a for a in range(p) if not any(mod(add(scale(3*a*a,mul(A,A)),I),p))]
    assert solutions==([3,38] if p==41 else [])
# All 41 lifts of each root for the two scalar classes
assert all(any(mod(add(scale(3*(k+41*l)**2,mul(A,A)),I),41**2))
           for k in [3,38] for l in range(41))
assert mod(mul(A,A),41)==(3,0,0,3)
assert (19**2+3*d)%41==0 and mod(scale(Q(1,19),D),41)==mod(scale(3,A),41)
Z=mod(scale(Q(1,2),add(scale(9,A),scale(-1,I))),41)
assert Z!=I and mod(mul(mul(Z,Z),Z),41)==I
assert mul(Z,Z)!=I and mod(add(add(mul(Z,Z),Z),I),41)==(0,0,0,0)
print('pure scales p<=510',41,3,38,'lifts',0,'Z mod 41',Z)
u=19
for n in range(1,21):
    m=41**n
    assert (u*u+3*d)%m==0 and u%41==19
    V=mod(scale(pow(u,-1,m),D),m)
    assert not any(mod(add(scale(3,mul(V,V)),I),m))
    Z=mod(scale(Q(1,2),add(scale(3,V),scale(-1,I))),m)
    assert mod(mul(mul(Z,Z),Z),m)==I
    assert mod(mul(Z,add(V,I)),m)==mod(add(V,scale(-1,I)),m)
    if n in (1,2,4,8,20):
        print('mod 41^'+str(n),'root',u,'deck',Z)
    u+=m*(-((u*u+3*d)//m)*pow(2*u,-1,41)%41)

def forms(D):
    triples=[]
    for a in range(1,isqrt(abs(D)//3)+1):
        for b in range(-a,a+1):
            c,r=divmod(b*b-D,4*a)
            if r or c<a or (b<0 and (abs(b)==a or c==a)):
                continue
            triples.append((a,b,c))
    return triples

def solutions(n):
    return [(x,y) for y in range(isqrt(4*n//1443)+1)
            for x in [isqrt(4*n-1443*y*y)]
            if (x-y)%2==0 and x*x+1443*y*y==4*n]

ff=forms(-1443)
assert len(ff)==8 and sum(a==b or a==c or b==0 for a,b,c in ff)==4
print('reduced forms',ff)
for n,pair in [(3,None),(3*11**2,(3,1)),(11*41,(19,1)),(3*41**2,(120,2))]:
    s=solutions(n)
    if pair is None:
        assert not s
    else:
        assert pair in s
    print('4 norm =',4*n,'(x,y) nonnegative',s)
assert (60-19)%41==0 and (60+19)%41!=0
assert (19-3)%11!=0 and (19+3)%11==0
print('order of either prime over 41 is four')
