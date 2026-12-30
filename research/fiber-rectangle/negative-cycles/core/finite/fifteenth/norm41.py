"""Link the original degree-three jet, the CM orbit and the two signs."""
from pathlib import Path
from math import gcd
from orbit41 import orbit
here=Path(__file__).resolve().parent
if not __debug__:raise ValueError('enable assertions')
p=41
D=-32231
def g(x):
    return x*x-x+(1-D)//4
def direct(t):
    # W_t=x-t*x^2+10*t^2*x^3+O(x^4)
    w=[0,1,-t,10*t*t]
    b=w
    for _ in range(3):
        b=[sum(w[i]*(j-i+1)*b[j-i+1] for i in range(1,j+1)) for j in range(4)]
    for k in (1,2):
        b=[0,(1-k)*b[1],6*b[1]+(2-k)*b[2],-24*t*b[1]+32*b[2]+(3-k)*b[3]]
    return 16*b[3]
assert direct(1)==1728 and direct(0)==3072
v=2*240+504
N=g(-2)
assert 3*328==v==24*p
assert N==8064 and g(18)==N+300==p*204
print('Fourier coefficient, norm, ideal relation',v,N,g(18))
H=list(map(int,(here/'hilbert41.txt').read_text().splitlines()[-1].split()))
A=orbit(H)
alt=[sum((-1)**i*x for i,x in enumerate(col))%p for col in zip(*A)]
d=len(H)-1
assert d==242 and len(alt)==d
sq=[0]*(2*d-1)
for i,x in enumerate(alt):
    for j,y in enumerate(alt):sq[i+j]+=x*y
for i in range(2*d-2,d-1,-1):
    x=sq[i]%p
    for j,h in enumerate(H):sq[i-d+j]-=x*h
assert [x%p for x in sq]==[3]+[0]*(2*d-2)
C=int((here/'genus41.txt').read_text().splitlines()[1])
assert 3==193*C*C%41==N*pow(64,-1,41)%41
assert pow(3,20,p)==p-1
print('alternating square, 193 C^2, N/64 mod 41',sq[0]%p,193*C*C%41,N*pow(64,-1,41)%41)
for t in range(p):
    n=direct(t)
    assert n==192*(16-82*t+75*t*t)
    assert n==48*(64-N*t*t+41*t*(204*t-8))
    assert n*pow(direct(0),-1,p)%p==(1-3*t*t)%p!=0
assert direct(1)//48==36==D%p
print('number of unit evaluations',p,'L3/48',direct(1)//48)
roots=[a for a in range(p) if g(a)%p==0]
assert roots==[18,24]
for a in roots:
    m=(-1-a)%p
    square=pow(m-1,20,p)
    assert square==(1 if a==18 else p-1)
    print('root, m, Euler value',a,m,square)
print('defects divided by 41 mod 41',(N-64*193*C*C)//41%41,(direct(1)//48-D)//41%41)

from fractions import Fraction as Q
tr=Q(82,16)
nm=Q(41**2-481,256)
assert 13*37==481 and 192*tr==984 and nm==Q(75,16)
assert 3072*(1-tr+nm)==1728
assert 481*pow(256,-1,p)%p==3
assert (256*193*C*C-481)%(41**2)==29*41
print('trace, norm, discrepancy mod 41^2 divided by 41',tr,nm,29)
