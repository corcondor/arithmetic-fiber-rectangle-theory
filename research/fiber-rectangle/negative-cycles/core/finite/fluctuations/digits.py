"""Borrow counts on complete input blocks. Standard library only.
Read the previously certified Taylor coefficients of D=5d.
"""
from pathlib import Path
from math import comb, sin, pi
root=Path(__file__).resolve().parents[1]/'ternary'
rows=(root/'jets.txt').read_text(encoding='utf8').splitlines()
D=[0]+[int(r.split()[1]) for r in rows[:26]]
assert all(x%5==0 for x in D)

def ell(u,r):
    assert 0<=r<=25
    y=0
    for a in D[r:0:-1]:
        y=(a//5+5*u*y)%5**r
    return u*y%5**r

def shifted_upper(j,x,r):
    return (ell(5*x+(j or 5),r)-int(j!=1))%5**r

def shifted(depth,j):
    ans=[1]+[0]*depth
    def visit(x,power,t):
        C=(shifted_upper(j,x,t+2)//power)%25
        e,c=divmod(C,5)
        ans[t+1]+=c+1
        if t+2==depth:
            ans[t+2]+=sum(1+(e+i)%5 for i in range(c+1))
        else:
            for i in range(c+1):visit(x+power*i,power*5,t+1)
    assert 2<=depth<=25
    visit(0,1,0)
    return ans

def brute(r,j):
    z=0
    for x in range(5**r):
        y=shifted_upper(j,x,r)
        for _ in range(r):
            if x%5>y%5:break
            x//=5;y//=5
        else:z+=1
    return z

def verif_cubic(tau,r):
    # all prefixes in one complete block
    M=5**r
    state=[0]*(r+1)
    count=[[0,0],[0,0]]
    for m in range(tau%5,M,5):
        s=1 if tau==0 else -1
        for _ in range(r.bit_length()):
            s=(s-(s**3-4*s+3*(m+1))*pow(3*s*s-4,-1,M))%M
        assert (s**3-4*s+3*(m+1))%M==0
        z=(m-(9 if tau==0 else 4)-s)%M
        t=int(tau!=0)
        last=t
        for i in range(2,r+1):
            u=int(z%5**i<m%5**i)
            count[last][u]+=1
            t+=u;last=u
        state[t]+=1
    expect=[[0,0] for i in range(r+1)]
    h=int(tau!=0)
    expect[h][h]=1
    for i in range(1,r):
        nxt=[[0,0]for j in range(r+1)]
        for j,(x,y)in enumerate(expect[:-1]):
            nxt[j][0]=3*x+2*y
            nxt[j+1][1]=2*x+3*y
        expect=nxt
    assert state==list(map(sum,expect))
    assert count[0][0]*2==count[0][1]*3 and count[1][0]*3==count[1][1]*2
    print('cubic',tau,r,*state)

def main(r=12):
    for tau in [0,-2]:verif_cubic(tau,8)
    for i in range(5):
        v=lambda j:sin((j+1)*pi/11)
        assert abs(sum(v(j) for j in range(4-i,5))-v(i)/(2*sin(pi/22)))<1e-12
    f=[shifted(r,j)for j in range(5)]
    C=[4,1,1,2,3]
    lo=hi=[1]*5
    print('r classes 0 1 2 3 4 total lower upper')
    for t in range(r+1):
        v=[x[t] for x in f]
        assert all(lo[c]==comb(t+c,c)for c in range(5))
        for j,c in enumerate(C):
            assert lo[c]<=v[j]<=hi[c]
            if t<=5:assert v[j]==brute(t,j)
        if t==2:assert sum(v)==55
        print(t,*v,sum(v),sum(lo[c]for c in C),sum(hi[c]for c in C))
        lo=[sum(lo[:i+1])for i in range(5)]
        hi=[sum(hi[4-i:])for i in range(5)]
if __name__=='__main__':main()
