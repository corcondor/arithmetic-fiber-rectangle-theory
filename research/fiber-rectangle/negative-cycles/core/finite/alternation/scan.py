"""Certify strict ordering in all listed sizes directly from contract.cpp."""
from math import factorial
from fractions import Fraction as Q
from subprocess import check_output
from concurrent.futures import ThreadPoolExecutor
import sys
from contract import charge_bound,disp

def check(pair):
    h,N=pair
    K=8
    cmd=[sys.argv[1],str(h),str(N),str(K)]
    head,*rows=check_output(cmd,text=True).splitlines()
    assert head==f"input {h} {N} {K} 416" and len(rows)==K
    dmax=Q(0)
    for s in (1,-1):
        x,y,u=charge_bound(h,N,s,K,scan=True)
        norm=(x*Q(7,10)+2*y)/(2*K+1)+2*u*u
        assert norm<Q(49,100)
        dmax=max(dmax,norm)
    slope=Q(0);higher=Q(0);tail=Q(0)
    for i,row in enumerate(rows,1):
        j,d,x,dx,y,dy=map(int,row.split())
        assert j==2*i and d==2**832*factorial(N)//factorial(N-j)
        assert x>=dx>=0 and y>=dy>=0
        v=Q((-1)**(h//2)*(x-y)-dx-dy,d)
        if j<h:assert x==y
        elif j==h:slope=v
        else:higher+=min(0,v)
        if i==K:tail=Q(49,51)*Q(max(x+dx,y+dy),d)
    lower=slope+higher-tail
    assert lower>0,(h,N,float(lower),float(slope),float(higher),float(tail))
    db=2**(h-1)*factorial(h-1)*factorial(h//2-1)
    return N**h*lower/db,tail/slope,dmax,N
if __name__=="__main__":
    for h,start in [(6,32),(8,128)]:
        with ThreadPoolExecutor(max_workers=3) as pool:
            table=list(pool.map(check,[(h,n) for n in range(start,512)]))
        a=min(table)
        b=max(table,key=lambda x:x[1])
        c=max(table,key=lambda x:x[2])
        print("h",h,"N",start,"..511 rows",len(table),"PASS")
        print("minimum normalized lower bound (rounded)",disp(a[0],12),"at",a[3])
        print("max tail / signed leading lower bound",disp(b[1],12),"at",b[3])
        print("max moment test expression",disp(c[2],12),"at",c[3],"below 0.49")
