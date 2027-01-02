"""Exact finite data for plane.md. All reductions in F_7."""
from functools import cache
from slopes.check import (companion as make_companion,exceptional,jet,half,conv,polynomial_a,companion_data)
from classify import with_E,G,H

if not __debug__:
    raise RuntimeError("Enable assertions")

E=exceptional()

def values(j,N=24):
    # Exponential derivatives of the A-flow and of its first variation.
    u,y=[1],[1]
    for k in range(1,N):
        u.append(half((k+1)*conv(k-1,lambda a,b:u[a]*u[b]*polynomial_a(a+1,b+1,0)))%7)
        y.append(((k+j)*conv(k-1,lambda a,b:y[a]*u[b]*polynomial_a(a+j,b+1,0)))%7)
    assert (u[7],y[7])==(4,{4:5,6:3}[j])
    c,d=[(k+1)**4*u[k]%7 for k in range(N)],[(k+j)**4*y[k]%7 for k in range(N)]
    result=[(0,0)]
    for s in range(1,N+1):
        result.append((c[0],d[0]))
        def t(i,l):
            return 2*i*(2*(i+l)**2-l*l)
        cc=[(c[k+1]+conv(k,lambda a,b:t(a+s,b+1)*c[a]*u[b]))%7 for k in range(N-s)]
        dd=[(d[k+1]+conv(k,lambda a,b:t(a+s+j-1,b+1)*d[a]*u[b]+t(a+s,b+j)*c[a]*y[b]))%7 for k in range(N-s)]
        c,d=cc,dd
    return result


@cache
def variation(j,l=0):
    total=0
    for powers,c in E.items():
        for sj in range(4):
            for sl in range(4) if l else [-1]:
                if sl==sj:
                    continue
                x,y,v=0,0,c
                for i,d in enumerate(powers):
                    r=j if i==sj else l if i==sl else 1
                    o=d-4+2*(i==sl)
                    v*=r**d
                    if i:
                        v*=x*o-r*y
                        x,y=x+r,y+o+2
                    else:
                        x,y=r,o
                total+=v
    assert total%4==0
    return (total//4)%7


def alpha(s):
    return (4*s*jet(E,s+1)-2*s*4)%7


def epsilon(s,j):
    return (4*s*jet(E,s+j)+4*s*variation(j,s+1)-2*s*variation(j))%7


def independent(W,j):
    def seed(b,u):
        return {(i,r+b-1,mask):x*i**(b-1) for (i,r,mask),x in u.items()}
    def bracket(f,g):
        out={}
        for (i,r,a),x in f.items():
            for (l,s,b),y in g.items():
                if a&b:
                    continue
                key=i+l,r+s,a|b
                out[key]=out.get(key,0)+x*y*(i*(s-2)-l*(r-2))
        return {k:v for k,v in out.items() if v}
    d=with_E(W,{(1,-2,0):1,(j,-2,1):1},seed,bracket,bit=2)
    return tuple(int(sum(v for (i,r,m),v in d.items() if m==mask))%7 for mask in (0,1))


def main():
    assert [alpha(s) for s in range(7)]==[0,0,0,3,1,2,0]
    T={4:[0,4,2,5,6,5,0],6:[0,5,3,5,1,4,1]}
    data={j:values(j) for j in T}
    for j in T:
        assert variation(j)==2 and (-(4*j+10)*variation(j)+(2*j-16)*4)%7==0
        assert [epsilon(s,j) for s in range(7)]==T[j]
    assert [data[4][i][1] for i in (14,8,13,9,16)]==[2,2,2,1,4]
    assert data[6][6][1]==5 and data[4][9][0]==1
    companion=make_companion(E)
    companions=companion_data(24)
    determinants=[]
    for m in range(5,25):
        j=6 if m%7==3 else 4
        s=m-4
        g,u=data[j][m]
        a,b=data[j][s]
        h=alpha(s)*a%7
        v=(alpha(s+j-1)*b+epsilon(s,j)*a)%7
        if m<=7:
            assert (g,u)==independent(G(m),j)
            assert (h,v)==independent(H(m),j)
        if m%7==6:
            g=companions[m][0]%7
            h=jet(companion,s+1)*4*s*a%7
        determinant=(g*v-h*u)%7
        assert determinant
        if m in (5,6,7,11):
            determinants.append(determinant)
    assert determinants==[4,5,3,3]
    print("first and mixed variations, 7-step seeds and determinants OK")
    print("exceptional m=5,6,7,11:", determinants)


if __name__=="__main__":
    main()
