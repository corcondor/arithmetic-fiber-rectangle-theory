"""Degree nine for a disjoint replacement. Use python -B replace.py."""
from math import comb
from itertools import product
from bridge import mat,info
A,B=[[[0,8],[0,1],[1,2],[1,5],[2,3],[2,4],[5,6],[5,7],[8,9],[8,11],[9,10]],[[0,6],[0,10],[0,1],[1,2],[1,5],[2,3],[2,4],[6,7],[7,8],[7,9],[10,11]]]
L=12
unit=[1]+[0]*L
def mul(x,y):
    return [sum(x[j]*y[k-j] for j in range(k+1)) for k in range(L+1)]
def col(E,j):
    v=[[int(i==j) for i in range(12)]]
    for l in range(L):
        t=[-a for a in v[-1]]
        for a,b in E:
            t[a]-=2*v[-1][b]
            t[b]-=2*v[-1][a]
        v.append(t)
    return list(zip(*v))

def build(E):
    M=[col(E,j) for j in range(12)]
    return [(M[i][i],[sum(C) for C in zip(*M[i])]) for i in range(12)]

def test(k,W,trees):
    out=[]
    for data in trees:
        t=[0]*(L+1)
        for d,y in data:
            M=[a+b for a,b in zip(d,mul([0,1,W]+[0]*(L-2),mul(y,y)))]
            M[0]-=1
            p=unit
            for j in range(k+1):
                z=(-1)**j*comb(k-2+j,j)
                t=[a+z*b for a,b in zip(t,p)]
                p=mul(p,M)
        out.append(t)
    return [b-a for a,b in zip(*out)]

def diff(x):
    y=[]
    while x:
        y.append(x[0])
        x=[a-b for a,b in zip(x[1:],x)]
    return y
if __name__=='__main__':
    assert __debug__
    f=[build(E) for E in (A,B)]
    a,b=[[sum(q) for q in zip(*(w for d,w in D))] for D in f]
    print('W_B - W_A',[v-u for u,v in zip(a,b)])
    assert [v-u for u,v in zip(a[:9],b[:9])]==[0]*8+[1024]
    for k in range(2,11):
        t=[test(k,u,f) for u in range(k//2+1)]
        print('exponent',1-k,'degree',k,'in binomial(W,i) basis',diff([r[k] for r in t]))
        print('lower nonzero degrees',[(i,diff([r[i] for r in t])) for i in range(k) if any(r[i] for r in t)])
    for n in [12,13,14,17,24,26]:
        extras=[] if n<14 else [(12,13)]
        if n>=17:extras.extend([(13,14),(13,15),(12,14),(13,16)])
        sa,sb=[info(mat(n,0,E+extras))[-1] for E in (A,B)]
        print(n,'B-A',[b-a for a,b in zip(sa,sb)])
