from itertools import combinations
from collections import Counter
from math import comb, prod
from pathlib import Path
import sys
if not __debug__: raise RuntimeError("Keep assertions enabled.")
def example(bit=0,a=1,w=2,s=2):
    r=1<<(2*s)
    d=r+w
    m=d+2*s
    n=m+a
    A=[[int(i!=j) for j in range(n)] for i in range(n)]
    def neg(i,j):
        A[i][j]=A[j][i]=-1
    for i in range(r):
        for j in range(2*s):
            if (i>>j)&1:
                neg(i,d+j)
        for z in range(m,n):
            if (i.bit_count()+bit)%2:
                neg(i,z)
    for j in range(s,2*s):
        neg(d+1,d+j)
        for z in range(m,n):
            neg(z,d+j)
    for i in range(r+w//2,d):
        for z in range(m,n):
            neg(i,z)
    return A
def triangles(A):
    n=len(A)
    M=[[0]*n for i in range(n)]
    for i,j,k in combinations(range(n),3):
        if A[i][j]*A[j][k]*A[k][i]<0:
            for x,y in ((i,j),(i,k),(k,j)):
                M[x][y]+=1
                M[y][x]+=1
    w=Counter(sum(x)//2 for x in M)
    c=Counter(M[x][y] for x,y in combinations(range(n),2))
    f=Counter(tuple(sorted(x)) for x in M)
    return w,c,f

def matrices(s,quick):
    # Deletion coefficients as vectors, so the test is simultaneous for every p.
    m=2*s
    edges=list(combinations(range(m),2))
    masks=[sum(1<<v for v in e) for e in edges]
    pick=[[] for v in range(m)]
    for t in range(s):
        for j in combinations(range(len(edges)),t):
            use=sum(masks[i] for i in j)
            if use.bit_count()!=2*t:continue
            mask=sum(1<<i for i in j)
            for i in range(m):
                if not use>>i&1:pick[i].append((mask,t))
    count=0
    for Y in range(1<<len(edges)):
        if quick and s==3 and Y%157 and Y not in (7,32767):continue
        for i in range(m):
            B,D=[0]*s,[0]*s
            for mask,t in pick[i]:
                B[t]+=1-2*((mask&Y).bit_count()%2)
                D[t]+=int(mask&Y==mask)
            for t in range(s):
                rhs=sum((-2)**a*comb(m-1-2*a,2*t-2*a)*prod(range(1,2*t-2*a,2))*D[a]
                        for a in range(t+1))
                assert rhs==B[t]
        count+=1
    print("s",s,"edge signings checked for the deletion identity",count,flush=True)
def path_table():
    path=Path(__file__).resolve().parents[1]/'results'/'circuit_paths.txt'
    lines=path.read_text().splitlines()
    cases={}
    for i,line in enumerate(lines):
        if " b_after-b_before " in line:
            name=line.split(' n=')[0]
            data=list(map(int,lines[i+1].split()))
            assert int(line.split()[-1])==len(data)+2
            cases[name]=data
        if line.startswith('K23 signed'):
            rows=[tuple(map(int,line.split())) for line in lines[i+1:i+22]]
    assert len(cases)==10 and lines[-1]=='PASS'
    for name in ('remove one','remove seven','two zero columns cancellation'):
        assert not any(cases[name])
    pos=cases['restore positive']
    assert pos[:7]==[0]*6+[768] and pos==cases['connect leaves']
    assert cases['restore negative']==[-n for n in pos]
    assert cases['all positive']==[5*n for n in pos]
    A=cases['change one zero sign']
    B=cases['change one P sign']
    assert A[:7]==[0]*6+[-512] and B[:7]==[0]*6+[1024]
    assert cases['first matching sum zero only'][:8]==[0]*7+[6144]
    for i,(j,a,b,c,d,e,f) in enumerate(rows):
        assert j==i+3 and a+b==c+d and e==f and 2*e==A[i] and -2*a==B[i]
    print("Path counts checked at all lengths, 10 cases and 21 endpoint identities.")
def main():
    for a in (1,2):
        (w,c,f),(x,y,g)=[triangles(example(i,a)) for i in (0,1)]
        total=sum(k*n for k,n in w.items())//3
        assert sum(k*n for k,n in x.items())==sum(k*n for k,n in w.items())==3*total
        assert f!=g
        if a==1:assert total==493 and (w[55],x[55])==(1,0)
        print(a,'triangles',total)
        print('vertices',sorted(w.items()),sorted(x.items()))
        print('different parts of edge histograms',c-y,y-c)
        print('different edge profiles',sum((f-g).values()),sum((g-f).values()))
    path_table()
    for s in (2,3):matrices(s,"--quick" in sys.argv)
    print('PASS')
if __name__=='__main__':main()
