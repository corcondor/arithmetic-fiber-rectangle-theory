"""Independent spectral enclosures for even total size, scaled by g.
Python 3.10+, stdlib only. Reuse only the row orbit construction.
"""
from larger import orbit_data
from fractions import Fraction as Q
from math import factorial,comb
from paths import interval,law,fixed
from concurrent.futures import ProcessPoolExecutor
if not __debug__:raise RuntimeError("enable assertions")

def matrix(N,sign):
    # Retain both inversion partners; this works for zero block magnetization.
    base,w=orbit_data(sign)
    M=(N-8)//2+int(sign==1)
    size=M+1
    def idx(i,t,u):
        return (i*size+t)*size+u
    cost=[]; weights=[]; A=[]; inv=[]; ground={}
    for i,(a,b,c,flip,row) in enumerate(base):
        for t in range(size):
            for u in range(size):
                j=len(A)
                assert j==idx(i,t,u)
                z=b+2*(t+u-M)
                E=(a*a+N*N-z*z)//2+c+2*a*(t-u)
                if E==0:
                    assert abs(z)==N and a==0
                    ground[z]=j
                else:assert E>=2
                cost.append(E)
                weights.append(w[i]*comb(M,t)*comb(M,u))
                inv.append(idx(flip,M-t,M-u))
                links=[(idx(k,t,u),v) for k,v in row.items()]
                for d,l in [(size,t),(1,u)]:
                    if l:links.append((j-d,l))
                    if l<M:links.append((j+d,M-l))
                assert sum(v for k,v in links)==N+4
                A.append(links)
    assert sum(weights)==2**(N+4) and len(ground)==2
    p,q=ground[N],ground[-N]
    assert weights[p]==weights[q]==6 and inv[p]==q
    return cost,weights,A,inv,p,q

def solve(bundle,m,parity,digits,V):
    E,w,A,flip,p,q=bundle
    T=10**digits
    S=10**(digits+14)
    x=[0]*len(A); x[p]=S; x[q]=parity*S
    z=0
    half=[(i,v,E[i]*m*S) for i,v in enumerate(A) if E[i] and i<=flip[i]]
    for _ in range(100):
        y=x.copy()
        for i,links,d in half:
            if parity<0 and i==flip[i]:continue
            a=0
            for j,c in links:a+=x[j]*c
            y[i]=a*S//(d-z)
            y[flip[i]]=parity*y[i]
        nz=-sum(c*y[j] for j,c in A[p])
        if abs(nz-z)*T*100<S:
            err=norm=0
            for i,row in enumerate(A):
                assert y[flip[i]]==parity*y[i]
                r=(m*E[i]*S-nz)*y[i]-S*sum(c*y[j] for j,c in row)
                err+=w[i]*r*r
                norm+=w[i]*y[i]*y[i]
            assert err*T*T<norm*S*S
            e=Q(nz,S)
            assert e+Q(1,T)<-(4+V)/m
            return e
        x,z=y,nz
    raise RuntimeError("convergence")

def run(N):
    m=2048
    n=N+4
    digits=6*N+20
    assert (n+8)*(n+1)<4*(2*m-n-1)
    results=[]
    for sign in (1,-1):
        V=sum(Q(a,2*(N-1+b)) for a,b in law(4,N,sign))
        data=matrix(N,sign)
        e,o=[solve(data,m,s,digits,V) for s in (1,-1)]
        t=Q(2,10**digits)
        assert o-e>t
        lo,hi=interval(law(4,N,sign))
        B=Q(2*N,2**(N-1)*factorial(N-1)*m**(N-1))
        R=(o-e-t)/(B*hi),(o-e+t)/(B*lo)
        results.append((o-e,fixed(R,12),len(data[0])))
    p,q=results
    assert p[0]-q[0]>2*t
    excess=100*((p[0]-t)/(q[0]+t)-1),100*((p[0]+t)/(q[0]-t)-1)
    return f'{n} {N} {2**n} {p[2]} {q[2]} {digits} {p[1]} {q[1]} {fixed(excess,12)}'
if __name__=="__main__":
    print("spins N dimension orbits+ orbits- residual_digits ratio+ ratio- percent_at_1/2048")
    with ProcessPoolExecutor(max_workers=4) as p:
        for line in p.map(run,range(8,25,2)):print(line,flush=True)

