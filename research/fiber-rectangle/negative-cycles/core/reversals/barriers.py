"""Exact central-edge and full sorted-path barrier checks.
Original idea by Yuta Shibahara. Joint research by Yuta Shibahara and AI.
"""
if not __debug__:
    raise RuntimeError("Keep assertions enabled")

from collections import Counter
from math import comb
from itertools import product

def packet(h,z):
    # z=0 contains zero, z=1 has minimum magnitude two.
    return Counter({h-2*j:comb(h,j) for j in range(h+1) if (j-h//2)%2==z})

def staircase(counts, M, u, v):
    # v times the energy cost at eta=u/v. Check the maximum on
    # each constant-charge run, including its interior lattice points.
    n=sum(counts.values())
    best=t=prefix=0
    assert v>0 and 0<u<=v and n%2 and M%2==0
    for q,l in sorted(counts.items()):
        # Continuum vertex on the extended parabola solves
        # 2*v*(n-2*tau) + 2*u*q=0.
        a=(v*n+u*q)//(2*v)
        for j in [t,t+l,a,a+1]:
            if t<=j<=t+l:
                val=v*(2*j*(n-j)+M*M//2)+u*(M+2*(prefix+(j-t)*q))
                best=max(best,val)
        t+=l
        prefix+=l*q
    assert t==n and prefix==-M
    return best

def compare(h,s,u,v,raw):
    h1=h//2
    packs=[packet(h,z) for z in (0,1)]
    U,V=[sum(abs(q)*n for q,n in c.items()) for c in packs]
    gap=4*comb(h-2,h1-1)
    assert V-U==gap
    n=2**(h-1)+s
    base=(n*n-1)//2
    out=[]
    for neg in (0,1):
        roots=[]
        for k in range(h1+1):
            z=(neg+k)%2
            expect=v*(base+2*k*k)-u*((U,V)[z]+2*s*k-4*(z and k>0))
            for M in {2*k,-2*k}:
                counts=packs[z].copy()
                counts[-M]+=(s+1)//2
                counts[M]+=(s-1)//2
                if raw:
                    c=raw[neg,M].copy()
                    c[-M]+=(s+1)//2
                    c[M]+=(s-1)//2
                    assert c==counts
                assert staircase(counts,M,u,v)==expect
            roots.append(expect)
        assert roots[0]==v*base-u*(U,V)[neg]
        out.append(min(roots))
    b=out[0]-out[1]
    if s==1:
        assert b==min(u*gap,2*(v+u))
    if u==v:
        g=4 if s==1 else 0 if s<h else (-1)**h1*min(2*(s-h+1),gap-4)
        assert b==v*g
    if 2*u==v and 7<=s<=2*h-1:
        assert b==v*(-1)**((s+1)//4)
    return out

def direct(h):
    res={}
    for col in product((-1,1),repeat=h):
        neg=int(col.count(-1)%2)
        for j in range(h+1):
            val=sum(col[:j])-sum(col[j:])
            res.setdefault((neg,2*j-h),Counter())[val]+=1
    return res

def run():
    cases=0
    for h in range(4,35,2):
        raw=direct(h) if h<=10 else None
        for s in list(range(1,2*h+8,2))+[2**h+1]:
            for u,v in [(1,13),(1,3),(1,2),(2,3),(5,6),(1,1)]:
                compare(h,s,u,v,raw)
                cases+=1
    print("even h=4..34; 6 coupling choices; verified parameter triples",cases)
    for h in [4,6,8,10]:
        for u,v in [(1,1),(1,2)]:
            print("h",h,"eta",str(u)+"/"+str(v),"entries s:v*B+,v*B-,v*(B+-B-)")
            for s in range(1,2*h+4,2):
                x,y=compare(h,s,u,v,None)
                print(s,x,y,x-y)
    assert compare(4,1,1,1,None)==[28,24]
if __name__=="__main__":
    run()
