"""Finite checks for the Monster insertions. Python >=3.10."""
from math import comb,prod
from itertools import product,permutations,combinations
from collections import Counter
if not __debug__:raise ValueError("Keep assertions on")

def spin(m):
    # Twice spin J -> multiplicity by Clebsch-Gordan.
    a={0:1}
    for _ in range(m):
        b=Counter()
        for j,d in a.items():
            if j:b[j-1]+=d
            b[j+1]+=d
        a=b
    closed={m-2*i:comb(m,i)-(comb(m,i-1) if i else 0) for i in range(m//2+1)}
    assert a==closed and sum((j+1)*d for j,d in a.items())==2**m
    return a

M=2**46*3**20*5**9*7**6*11**2*13**3*17*19*23*29*31*41*47*59*71
B=2**41*3**13*5**6*7**2*11*13*17*19*23*31*47
assert M//(2*B)==97239461142009186000 and M%(2*B)==0
print("Index of 2.B",M//(2*B))
d=196883
assert 2**17<d and comb(20,10)<d and comb(21,10)>d
print("All 13 spins",2**13,"common field bound",comb(20,10))
for n in range(1,43):spin(n)
for l in (12,13):
    a,b=spin(l+1),spin(l)
    print("spins",13+2*l,"largest common multiplicity",max(a.values())*max(b.values()))
assert spin(14)[4]*spin(13)[3]==572572
for l in range(0,15,2):
    a,b=spin(l+1),spin(l)
    m=a[1]*b[0]
    print("core copy",13+2*l,a[1],b[0],m)
    assert (m>=d)==(l==14)
assert m==613470
chars=(196883,4371,275)
assert chars[0]-chars[2]==48*(chars[1]-chars[2]) and chars[1]-chars[2]==4096

def test(sign):
    cols=[a for a in product((-1,1),repeat=4) if prod(a)==sign]+[(-1,)*4]
    A=Counter(cols)
    assert all(sum(row)==-1 for row in zip(*cols))
    R=sum(Counter(tuple(v[i]for i in p)for v in cols)==A for p in permutations(range(4)))
    assert R==24
    def edge(i,j):
        if j<4:return -1
        if i>=4:return 1
        return cols[j-4][i]
    E=[(i,j,edge(i,j))for i,j in combinations(range(13),2)]
    H=Counter()
    for z in product((-1,1),repeat=13):
        en=-sum(a*z[i]*z[j]for i,j,a in E)
        H[en]+=1
        b=sum(z[4:12])
        a=z[-1]
        outside=-sum(e*z[i]*z[j]for i,j,e in E if j<12)
        eff=outside-a*b+a*sum(z[:4])-(a*a-15)//2+14//2
        assert eff==en+14
    Z=[Counter({e+14:n*(m-d+c)for e,n in H.items()})for c in chars]
    for e,n in H.items():
        v,w,u=[z[e+14]for z in Z]
        assert w-u==4096*n and v-u==48*(w-u)
    print("sign, row permutations, max column count, energy bins, classical ground",sign,R,max(A.values()),len(H),min(H))
    return H
P=test(1)
N=test(-1)
def htexp(H):
    return sum(n*sum((-1)**j*comb((e+78)//2,j)*comb((78-e)//2,6-j)
                     for j in range(7))for e,n in H.items())//8192
assert htexp(P)-htexp(N)==-96
print("[x^6]W",htexp(P),htexp(N),"delta b6",-(htexp(P)-htexp(N))//2)

def cat(d):return comb(2*d,d)//(d+1)
def capacity(d):return cat(d)*cat(d+1)
def jcoeff(n):
    # q*j = E4^3 * prod (1-q^k)^(-24).
    N=n+1
    def sig(i,r):return sum(d**r for d in range(1,i+1)if i%d==0)
    A=[1]+[240*sig(i,3)for i in range(1,N+1)]
    S=[0]+[24*sig(i,1)for i in range(1,N+1)]
    C=[1]
    for i in range(1,N+1):
        t=sum(S[k]*C[i-k]for k in range(1,i+1))
        assert t%i==0
        C.append(t//i)
    for _ in range(3):
        C=[sum(A[k]*C[i-k]for k in range(i+1))for i in range(N+1)]
    assert C[:5]==[1,744,196884,21493760,864299970]
    C[1]=0
    return C
cs=jcoeff(100)
for L in [1,2,3,4,5,10,20,50,100]:
    size=sum(cs[:L+2])
    r=next(i for i in range(100)if capacity(i)>=size)
    assert capacity(r-1)<size<=capacity(r)
    print("L,d,n,dimension,capacity",L,r,13+4*r,size,capacity(r))
print("PASS")
