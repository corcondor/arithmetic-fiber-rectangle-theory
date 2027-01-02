"""The exceptional integer candidate at 41 and the auxiliary field -5207."""
from pathlib import Path
from characters import load
from fields41 import primes, reduced_forms, chi
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'thirteenth'))
from reductions import value
from curvature import direct
from trace import lie

def leg(x,p):
    a=pow(x,(p-1)//2,p)
    return a if a<=1 else a-p

def eta(a):
    return leg(a,41)*leg(a,127)

def main():
    assert __debug__
    table=load()
    assert table[41]==(set(),{22,38}) and table[127]==(set(),set())
    L=[0]+[a for i,a,b in lie(127)]
    assert len(L)==128
    for q in (41,127):
        u,w=table[q]
        assert {r for r in range(1,q-1) if L[r]%q==0}==u
        assert {r for r in range(1,q-1) if direct(q,r,q)[0]==0}==w
        S=sorted({-1,0}|u|w)
        a=[leg(r-1,q) for r in S]
        print(q,S,a)
        assert set(a)==({1} if q==41 else {-1})
    t0=sorted({(r-17)*pow(22,-1,41)%41 for r in [-1,0]})
    assert t0==[16,29]
    print('structural candidates t mod 41',t0)
    for r in [22,38]:
        d1,d2=direct(41,r,82)
        assert not d1 and d2
        c=value(41,r,2,d2,0,0)
        a=value(41,r,2,d2,1,0)
        b=(value(41,r,2,d2,1,1)-a)%41
        assert c and b
        t=-a*pow(b,-1,41)%41
        m=(r+41+82*t)%1681
        v=(m-17)*pow(22,-1,1681)%1681
        assert (d2,a,b,t,m,v)=={22:(27,7,19,32,1006,427),38:(17,26,10,22,202,1613)}[r]
        print('r, delta2, constant offset0, offset1 a b, root, m mod 1681, alpha mod 1681',r,d2,c,a,b,t,m,v)
    D=-41*127
    h=len(list(reduced_forms(D)))
    assert h==56 and eta(41)==0 and eta(11)==-1
    assert all(eta(p)==1 for p in [2,3,7,9043])
    print('discriminant and class number',D,h)
    rows={p:a for p,r,a,b in (map(int,l.split()) for l in (here/'residues.txt').read_text().splitlines()) if r==1}
    pp=list(primes(100000))
    assert sorted(rows)==pp[2:] and pp[:2]==[2,3]
    assert all(eta(p)==(leg(D,p) if p>2 else 1) for p in pp)
    S=[p for p in rows if eta(p)<0]
    assert all(rows[p] for p in S)
    print('inert at -5207 through 100000, above 32000, common above 32000',len(S),
          sum(p>32000 for p in S),sum(p>32000 and chi(p)<0 for p in S))

if __name__=='__main__':main()
