"""Validate first resonances. Use 'full' to recompute all three columns."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys, os
from fields41 import chi, primes
from characters import load
from sampling import quadratic
from curvature import direct

here = Path(__file__).resolve().parent
wanted = [p for p in primes(100000) if p>=5]
small = {(5,3):0,(7,1):0,(43,3):38,(349,3):136,(443,2):286,(619,3):583,(9043,1):7134}


def read_raw(lines):
    d={}
    for line in lines:
        p,r,a,b=map(int,line.split())
        assert 0<=a<p and (p,r) not in d
        assert (b==-1 if a else 0<=b<p)
        d[p,r]=(a,b)
    return d


def check(rows):
    assert sorted(rows)==[(p,r) for p in wanted for r in (1,2,3)]
    tab=load()
    assert {(p,r) for p,(_,w) in tab.items() for r in (1,2,3) if r in w}==set(small)
    hits={(p,r):b for (p,r),(a,b) in rows.items() if a==0}
    print('p r sign delta2 where delta1 vanishes')
    for p,r in sorted(hits):
        print(p,r,chi(p),hits[p,r])
    assert hits==small
    assert not any(10000<p<=32000 for p,r in hits)
    print('first discrepancies',len(rows),'primes',len(wanted))
    for sign in [-1,1]:
        S=[p for p in wanted if p>32000 and chi(p)==sign]
        print('32000<p<=100000, sign',sign,'primes',len(S))
        for r in (1,2,3):
            print('row',r,'delta1 zero, both zero',
                  sum(rows[p,r][0]==0 for p in S),sum(rows[p,r]==(0,0) for p in S))
    count=0
    for (p,r),(a,b) in sorted(rows.items()):
        if p>151:break
        first,second=direct(p,r,2*p)
        assert first==a and (a or second==b)
        count+=1
    print('original U through 2p, checked rows through p=151',count)
    print('first two inert primes above 32000, r, delta1, L_(2p+r) mod p^2, mod p')
    ps=[p for p in wanted if p>32000 and chi(p)<0][:2]
    assert ps==[32009,32027]
    z=list(map(int,(here/'sample.txt').read_text().split()))
    assert len(z)==6
    for i,y in enumerate(z):
        p,r=ps[i//3],i%3+1
        a,b=rows[p,r]
        L=[1,-36,1728][r-1]
        assert 0<=y<p*p and y%p==L*(-8*r*r*(r+1)*a)**2%p!=0
        print(p,r,a,y,y%p)


def regenerate(rows,mode):
    os.environ.setdefault('OMP_NUM_THREADS','4')
    with TemporaryDirectory() as t:
        def build(name):
            e=Path(t)/name
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fopenmp',
                            '-march=native',here/(name+'.cpp'),'-o',e],check=True)
            return e
        def test(exe,r,lo,hi,sign):
            value=subprocess.check_output([exe,str(lo),str(hi),str(r),str(sign)],text=True)
            got=read_raw(value.splitlines())
            assert got=={(p,r):rows[p,r] for p in wanted if lo<=p<=hi and (not sign or chi(p)==sign)}
        block=build('blocks')
        for r in (1,2,3):
            if mode=='full':
                test(block,r,5,100000,0)
            else:
                test(block,r,5,1027,0)
                for p in (9043,32027,65537,99971):
                    test(block,r,p,p,0)
        basic=build('primes')
        for r in (1,2):
            test(basic,r,32001,65535 if mode=='full' else 32101,-1)
        wide=build('wide')
        test(wide,1,65536,100000 if mode=='full' else 65600,-1)
    if mode=='full':
        assert quadratic([(p,r) for p in [32009,32027] for r in (1,2,3)])==list(map(int,(here/'sample.txt').read_text().split()))


if __name__=='__main__':
    if not __debug__ or sys.argv[1:] not in ([],['full'],['exact']):
        raise SystemExit('Run python3 -B verify.py [exact|full] with assertions')
    rows=read_raw((here/'residues.txt').read_text().splitlines())
    check(rows)
    if sys.argv[1:]:regenerate(rows,sys.argv[1])
