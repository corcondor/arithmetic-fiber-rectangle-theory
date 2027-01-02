"""Exact finite part of the all-depth proof in steps.md. Python >=3.10."""
from pathlib import Path
import sys
from math import factorial
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'equalmark'))
from weighted3 import tower
from weighted7 import P, W
from zoom import shifted, values, exact

if not __debug__:
    raise RuntimeError("Assertions required.")


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*x*det([a[:j]+a[j+1:] for a in rows[1:]])
               for j,x in enumerate(rows[0])) % 7


def series():
    n=28
    T=[list(tower(n,2,b)) for b in range(-2,n)]
    A=[None]+[a for a,g in T[2]]
    H=[None]
    physical=values(n,1)
    for i in range(1,n+1):
        h=[exact(u,i+2) for u in shifted([row[i-1][1]-i*A[i] for row in T[2:2+i]])]
        if i>=5:
            assert h[-1]==0 and -h[-2]==(9*i-12)*factorial(i-1)*factorial(i)//2
        for b,row in enumerate(T,-2):
            assert (i+2)*sum(q*b**k for k,q in enumerate(h))==row[i-1][1]-i*A[i]
        z=exact(T[2][i-1][1]-T[0][i-1][1],2*(i+2))
        p=(-1)**(i+1)*physical[i]
        assert 2*p-A[i]==exact(T[0][i-1][1]-i*A[i],i+2)
        if i<n:
            assert 2*i*i*A[i]-h[0]==exact(A[i+1],i+2)==(2*i*i+1)*A[i]-2*p-2*z
        if i<=8:
            print(i,A[i],p,z)
        H.append(P(h))
    assert all(A[i] for i in range(1,13))
    return [0]+[a%7 for a in A[1:]], H


def rules(a,h):
    tab={}
    for r in range(1,8):
        u,v,w=h[r],h[r+7],h[r+14]
        if a[r]:
            k=a[r+7]*pow(a[r],-1,7)%7
            m=(w-k*v).exact(v-k*u) if v!=k*u else P()
            j=(v-m*u)*pow(a[r],-1,7)
        else:
            k=0
            m=v.exact(u)
            j=P()
        tab[r%7]=k,m,j
        print("seed a h lambda A J",r,a[r],u.code(),k,m.code(),j.code())
        for i in range(r,len(a)-7,7):
            assert a[i+7]==k*a[i]%7 and h[i+7]==m*h[i]+j*a[i]
    for r in (6,8,14):
        assert not a[r] and h[r].order()=={6:0,8:0,14:4}[r]
        print("zero branch",r,"h",h[r].code(),"ord multiplier",tab[r%7][1].order())
    return tab


def orbit(start,step):
    t=start
    seen={}
    while t not in seen:
        seen[t]=len(seen)
        yield t
        t=step(t)
    print("preperiod, period",seen[t],len(seen)-seen[t])


def ht(a,h,tab):
    def at(r):
        return (a[r],*(h[r].val(b) for b in (0,-2,3)))
    def move(i,q):
        k,m,j=tab[i%7]
        return (k*q[0]%7,*((m.val(b)*y+j.val(b)*q[0])%7
                 for b,y in zip((0,-2,3),q[1:])))
    for i in range(1,8):
        print("r",i,"(a, D0, D3, P2, Z)")
        for u,v,w,y in orbit(at(i),lambda q:move(i,q)):
            d=(2*i*i*u-v)%7
            e=(2*i*i*u-y)%7
            p=(w+u)*4%7
            z=(v-w)*4%7
            print(u,d,e,p,z)
            assert e or d
            assert e or i==3
            assert u or z
    for r in (13,14,15):
        print("central residue start",r)
        rows=range(r-2,r+4)
        for t in orbit(tuple(map(at,rows)),lambda t:tuple(move(i,q) for i,q in zip(rows,t))):
            u=[q[0] for q in t]
            p=[(q[0]+q[2])*4%7 for q in t]
            z=[(q[1]-q[2])*4%7 for q in t]
            d3=[(2*i*i*q[0]-q[3])%7 for i,q in zip(rows,t)]
            M=[[u[i-1],u[i],u[i+1],p[i]] for i in range(1,5)]
            bdet=(p[1]*d3[2]-p[2]*d3[1])%7
            assert bdet
            assert p[1]==({13:3,14:1}[r]*p[2])%7 if r!=15 else p[1]!=0
            w=(p[1]*z[2]-p[2]*z[1])%7
            print("D3 pair, det4, det2, detB",*d3[1:3],det(M),w,bdet)
            assert not u[2] and z[2]
            assert (p[2]==0)==(r==15)
            assert r==15 or (p[2]+z[2])%7==0
            assert det(M) and all(x in (1,6) for x in d3[1:3])
            assert bool(w)==(r!=14)


def physical():
    def one(r):
        u,v=W(r),W(r+7)
        if u.val(0):
            e=pow(u.val(0),-1,7)
            k=v.val(0)*e%7
            m=(W(r+14)-k*v).exact(v-k*u)
            j=(v-m*u)*e
        else:
            m=v.exact(u)
            j=P()
        return m,j
    rules={i%7:one(i) for i in (2,3,4,5,6,8,14)}
    marks=(0,1,2,5)
    def move(i,row):
        m,j=rules[i%7]
        return tuple((m.val(b)*z+j.val(b)*row[0])%7 for z,b in zip(row,marks))
    for r in (13,14,15):
        rows=range(r-1,r+2)
        init=tuple(tuple(W(i).val(b) for b in marks) for i in rows)
        print("physical marks",r,"det3 in V sign")
        for t in orbit(init,lambda t:tuple(move(i,row) for i,row in zip(rows,t))):
            d=det([row[1:] for row in t])
            print(d)
            assert d


if __name__=='__main__':
    a,h=series()
    tab=rules(a,h)
    ht(a,h,tab)
    physical()
    print("PASS")
