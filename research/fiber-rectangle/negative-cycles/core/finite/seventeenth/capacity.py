"""Integer verification of the ordinary rows and their simultaneous consequences."""
from pathlib import Path
import sys,os
from math import prod,comb,gcd
from collections import Counter
from functools import cache
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/s) for s in ('thirteenth','eighth')]
import scan, bounds
if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(0)
if not __debug__: raise RuntimeError("assertions required")
def source():
    data,D=scan.read()
    data={p:pair for p,pair in data.items() if p>=11}
    text=''
    for p,(u,w) in data.items():
        if u or w:text+=' '.join(map(str,[p,len(u),len(w)]+sorted(u)+sorted(w)))+'\n'
    return text
def rows():
    return [tuple(map(int,t.split())) for t in (here/'cells.txt').read_text().splitlines()]
@cache
def local():
    data,D=scan.read()
    data={p:pair for p,pair in data.items() if p>=11}
    data[14407]=set(),set()
    high={}
    for name in ('eighth/digits.txt','eleventh/nodes.txt'):
        for ln in (here.parent/name).read_text().splitlines():
            line=tuple(map(int,ln.split()))
            p,r,b=line[:3]
            high[p,r]=(b,bounds.root(*line))
    assert len(high)==445
    tbl={}
    for p,r,k,x,b,c in rows():
        assert p in data and (p,r) not in tbl and 0<=min(x,b,c)<=max(x,b,c)<p
        u,w=data[p]
        assert k==(0 if r in u&w or D.get((p,r))==0 else (1 if r in u else 2))
        if (p,r) in high:
            j,t=high[p,r]
            assert k==1 and b and (t-r)%p==0 and (x+b*((t-r)//p))%p==0
        tbl[p,r]=k,x,b,c
    assert set(tbl)=={(p,r) for p,(u,w) in data.items() for r in u|w}
    return data,tbl,high
@cache
def options(e):
    # Entries (r, B, a, simple_spectrum), with m=a mod p^B.
    data,tbl,high=local()
    answer={}
    for p,(u,w) in data.items():
        L=[]
        if p in (13,19,509):continue
        for r in sorted(u|w):
            k,x,b,c=tbl[p,r]
            if k==2 and r%2==e: continue
            if not b:
                if x:continue
                break
            T=-x*pow(b,-1,p)%p
            a=(r+p*(k-1+k*T))%(p*p)
            B,a=high.get((p,r),(2,a))
            L.append((r,B,a,int(bool(c))))
        else:answer[p]=L
    return answer

def direct():
    # Independent check with the complete polynomial including its factorial.
    from math import factorial
    sys.path.insert(0,str(here.parent/'sixteenth'))
    import lift16, norms
    _,D=scan.read()
    n=0
    for p in sorted(set(t[0] for t in rows() if t[0]<=71)):
        lift16.p=p
        K,B=lift16.kernel(4*p)
        for h,r,k,x,b,c in rows():
            if p!=h or not k: continue
            A=-sum(norms.multiplier(r,K,p))*pow(4,-1,p)%p
            assert (A!=0)==(k==1)
            s=A if k==1 else r*r*(r+1)*D[p,r]%p
            for T in (0,1):
                q=k-1+k*T
                m=r+q*p
                V=lift16.jet(m,3,K,B)
                fac=pow(4,m-1,p)*(factorial(m-1)//(p**q))*(m+1)*s**T
                H=p if k==1 else p**(q-T)
                for Z in (0,1):
                    val=sum(u*pow(1+p*Z,i,p**3) for i,u in enumerate(V))
                    assert (val-(x+b*T+c*Z)*H*fac)%(p*H)==0,(p,r,T,Z)
                    n+=1
    print("independent polynomial evaluations",n)

def alpha():
    from contextlib import redirect_stdout
    from io import StringIO
    sys.path.insert(0,str(here.parent/'fifteenth'))
    import integer
    with redirect_stdout(StringIO()):
        a=integer.lift()
    assert a==int((here.parent/'fifteenth/integer.txt').read_text().splitlines()[0].split()[-1])
    return a

def verify(e,h,d,N,l):
    K=6
    c=list(map(int,(here/f'aux{e}{h}.txt').read_text().split()))
    assert len(c)==d+1 and c[-1]
    assert all(sum(v*pow(y,i,l) for i,v in enumerate(c))%l for y in range(l))
    a,M=(17+22*alpha(),22*11**768) if h else (0,1)
    assert 0<=a<M
    Q=1
    n=0
    for p,L in options(e).items():
        if M%p==0:continue
        def score(k):
            return (d+1)*k-sum(k-j*B for _,B,_,_ in L for j in range((k+B-1)//B))
        k=max(range(K+1),key=score)
        Q*=p**k
        for _,B,w,_ in L:
            z=(w-a)*pow(M,-1,p**B)%(p**B)
            for j in range((k+B-1)//B):
                assert sum(v*comb(i,j)*z**(i-j) for i,v in enumerate(c) if i>=j)%p**(k-B*j)==0,(e,h,p,k)
                n+=1
    t=10**N
    b=(t*(t+1))**K*sum(abs(v)*(t//M)**i for i,v in enumerate(c))
    assert b<Q
    print('aux',e,h,'degree',d,'mod',l,'checks',n,'digits Q, bound',len(str(Q)),len(str(b)),'through 10^',N)

def digits(Q,k,extra=False):
    d=Q.bit_length()*30103//((1+int(extra))*100000*k)
    while (10**d*(10**d+1 if extra else 1))**k>=Q: d-=1
    return d


def counts():
    data,tbl,high=local()
    print('primes',len(data),'rows',len(tbl),'higher digits',len(high))
    print(sorted(Counter(k for k,x,b,c in tbl.values()).items()))
    print('skipped',[(p,r) for (p,r),(k,x,b,c) in tbl.items() if not k])
    print('zero index slope',[(p,r,x) for (p,r),(k,x,b,c) in tbl.items() if k and not b])
    print('zero parameter slope',[(p,r) for (p,r),(k,x,b,c) in tbl.items() if k and not c])
    for e in (-1,0,1):
        o=options(e)
        print('parity',e,'capacity frequencies',sorted(Counter(map(len,o.values())).items()))
        q=prod(p for p,L in o.items() if not L)
        print('spacing same parity d(d²-1)',digits(q,3))
        print('double root, first digit only',digits(prod(p for p,L in o.items() if all(c for _,_,_,c in L)),1,True))
    print('all usable primes',len(options(-1)),'structural only',digits(prod(options(-1)),1,True))
    print('s, initial, arbitrary interval, even initial, odd initial')
    assert 2**1000000>10**301029
    lb={p:(p**8192).bit_length()-1 for p in options(-1)}
    for s in (4,5,10,20,50,100):
        def Q(e):return prod(p**max(0,s-len(L)) for p,L in options(e).items())
        V=sum(lb[p]*(max(0,s-len(L)-1)**2//4) for p,L in options(-1).items())
        print(s,digits(Q(-1),s,True),(V*301029)//(8192*1000000*comb(s,2)),digits(Q(0),s,True),digits(Q(1),s,True))

def main():
    if sys.argv[1:]==['full']:
        import subprocess,tempfile
        with tempfile.TemporaryDirectory() as t:
            exe=Path(t)/'cells'
            os.environ.setdefault("OMP_NUM_THREADS","4")
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-march=native','-O3','-fopenmp',here/'cells.cpp','-o',exe],check=True)
            assert subprocess.check_output([exe],input=source(),text=True)==(here/'cells.txt').read_text()
    elif sys.argv[1:]:sys.exit("python3 -B capacity.py [full]")
    counts()
    for case in [(0,0,9,1153,5),(1,0,9,1159,3),(1,1,14,1413,2)]:verify(*case)
    direct()

if __name__=='__main__':main()
