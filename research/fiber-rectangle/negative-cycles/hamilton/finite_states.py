"""Finite Fourier inversion of the actual cycle walk and comparison model.
Python 3 and numpy. Symmetry is used only to fix a spanning tree.
All inputs are graphs generated below. Output is finite_states.csv.
"""
from itertools import combinations,permutations
import csv,math
import numpy as np

def fwht(z):
    y=z.copy()
    s=1
    while s<len(y):
        b=y.reshape(-1,2,s)
        a=b[:,0,:].copy()
        b[:,0,:]+=b[:,1,:]
        b[:,1,:]=a-b[:,1,:]
        s*=2
    return y

def curves(r,s,j):
    n=r+s
    edges=list(combinations(range(r),2)) if not s else [(i,r+b) for i in range(r) for b in range(s)]
    N=len(edges)
    bit={e:1<<k for k,e in enumerate((v for v in edges if v[0] and (not s or v[1]!=r)))}
    size=1<<len(bit)
    assert len(bit)==N-n+1
    def mask(order):
        w=0
        for i,u in enumerate(order):
            a,b=sorted((u,order[i-1]))
            w^=bit.get((a,b),0)
        return w
    freq=np.zeros(size,dtype=np.int64)
    if s:
        k=j//2
        for a in combinations(range(r),k):
            for p in permutations(a[1:]):
                for q in permutations(range(r,n),k):
                    if q[0]>q[-1]:continue
                    cyc=[x for T in zip((a[0],*p),q) for x in T]
                    freq[mask(cyc)]+=1
        h=math.perm(r,k)*math.perm(s,k)//j
    else:
        for a in combinations(range(r),j):
            for p in permutations(a[1:]):
                if p[0]>p[-1]:continue
                freq[mask(a[:1]+p)]+=1
        h=math.perm(n,j)//(2*j)
    assert freq.sum()==h and freq.max()==1
    w=fwht(freq)
    assert w@w==h*size
    assert (abs(w)==h).sum()==(1 if s else 2)
    B=N//2 if r==2 else N
    diff=np.sort(abs(w[abs(w)!=h]))[-1]
    if (not s and r>=7) or s>=6:
        assert h-diff==2*j*h//N
    z=w/h
    M=size if s else size//2
    count=np.arange(size,dtype=np.uint32)
    # Lift chord subsets back to even-degree edge subsets. The extra constraint
    # for the complete graph is that total parity equals (t*j)%2.
    wt=np.zeros(size,dtype=np.int16)
    leaves=[0]*n
    for (a,b),e in bit.items():
        f=(count&e)>0
        wt+=f
        leaves[a]^=e
        leaves[b]^=e
    if s:
        leaves[0]=0
        for i in range(1,r): leaves[0]^=leaves[i]
        leaves[r]=0
        for e in range(r+1,n):leaves[r]^=leaves[e]
        assert leaves[0]==leaves[r]
    for i in range(1,n):
        v=count&leaves[i]
        for shift in [16,8,4,2,1]:v^=v>>shift
        wt+=(v&1).astype(np.int16)
    if r==2: wt//=2
    xs=sorted(set([1,2,3,4,*[max(1,round(N*(math.log(B)+2*c)/(4*j))) for c in (-1,-.5,0,.5,1,2)]]))
    for t in xs:
        if (h**t)*size<2**62:
            counts=fwht(np.power(w,t))
            assert counts.min()>=0 and abs(counts).sum()==size*h**t
            q=counts/(size*h**t)
        else:
            q=fwht(np.power(z,t))/size
        assert abs(q.sum()-1)<1e-10 and q.min()>-1e-14
        active=np.ones(size,dtype=bool) if s else ((wt-t*j)%2==0)
        assert active.sum()==M and abs(q[~active]).sum()<1e-9
        p=q[active].clip(min=0)
        po=np.sqrt(p).sum()**2/M
        assert (abs(po-h/M)<1e-9 if t==1 else 0<=po<=1+1e-8),(r,s,j,t,po,h/M)
        tv=np.abs(p-1/M).sum()/2
        beta=(1-2*j/N)**t
        c=2*j*t/N-math.log(B)/2
        f=p*M
        g=(1-beta)**wt[active]*(1+beta)**(B-wt[active])
        l2=math.sqrt(((f-g)**2).mean())
        gap=(np.square(f).mean()-1)
        assert abs(gap+1-(M/size)*np.power(z,2*t).sum())<1e-7
        yield [r,s,j,B,M,h,t,round(c,8),round(po,10),round(math.exp(-math.exp(-2*c)/4),10),round(tv,10),round(l2,9),round(gap,9)]
def main():
    with open("finite_states.csv","w",newline="",encoding="utf8") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow('r s length B M cycles copies actual_c optimal_success limit TV L2_density_error chi2'.split())
        total=0
        for r,s in [(v,0) for v in range(4,9)]+[(2,8),(2,18),(3,7),(3,10),(4,6),(4,7),(5,6)]:
            count=0
            for j in range(4,2*r+1,2) if s else range(3,r+1):
                for row in curves(r,s,j):
                    w.writerow(row);count+=1
            print('K',r,s,'points',count,flush=True)
            total+=count
    print(total,'PASS')
if __name__=="__main__": main()
