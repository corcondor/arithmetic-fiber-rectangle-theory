"""Verify exact interval, sign, consistency and independent direct evaluations."""
from pathlib import Path
import sys, os, subprocess
from tempfile import TemporaryDirectory
from math import isqrt
here=Path(__file__).resolve().parent
if not __debug__ or sys.argv[1:] not in ([],['direct'],['full']):
    raise ValueError('use python3 -B range15.py [direct|full]')
def rows(file):
    return [tuple(map(int,l.split())) for l in file.read_text().splitlines()]
def inert(p):
    return pow(-32231,p//2,p)==p-1
def readpairs(data):
    table={}
    for p,r,x,y in data:
        assert 0<=x<p and (p,r) not in table
        assert (0<=y<p if not x else y==-1)
        table[p,r]=(x,y)
    return table
ps=[p for p in range(5,200001,2) if inert(p) and all(p%k for k in range(3,isqrt(p)+1,2))]
old=readpairs(rows(here.parent/'fourteenth'/'residues.txt'))
data=rows(here/'signed.txt')
assert data==sorted(data)
new=readpairs(data)
extra=[p for p in ps if p>100000]
assert set(new)=={(p,r) for p in extra for r in [1,2,3]}
allrows={**old,**new}
for lo,hi in [(4,32000),(32000,100000),(100000,200000),(32000,200000),(4,200000)]:
    qs=[p for p in ps if lo<p<=hi]
    fails=[(p,r,y) for p in qs for r in (1,2,3) for x,y in [allrows[p,r]] if not x]
    print('inert',lo,'< p <=',hi,len(qs),'primes, first failures (p,r,delta2)',fails)
    assert fails==([(43,3,38)] if lo==4 else [])
assert len(extra)==4184
indices=[extra[i] for i in (0,len(extra)//2-1,-1)]
for p in indices:
    x=new[p,1][0]
    print('p, delta1 at 1, L_(2p+1) modulo p',p,x,256*x*x%p)
if sys.argv[1:]:
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'verify'
        def build(src):
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-march=native','-fopenmp','-std=c++17',src,'-o',exe],check=True)
        def run(a,b,r):
            w=subprocess.check_output([exe,str(a),str(b),str(r),'-1'],text=True)
            return [tuple(map(int,l.split())) for l in w.splitlines()]
        build(here.parent/'fourteenth'/'wide.cpp')
        for p in indices:
            assert run(p,p,1)==[(p,1,*new[p,1])]
        if sys.argv[1:]==['full']:
            build(here/'signed.cpp')
            for r in (1,2,3):
                assert sorted(run(100001,200000,r))==[w for w in data if w[1]==r]
vals=list(map(int,(here/'square15.txt').read_text().split()))
edges=[indices[0],indices[-1]]
assert len(vals)==2
for p,x in zip(edges,vals):
    assert 0<x<p*p and x%p==256*new[p,1][0]**2%p!=0
    print('direct reversal p, index, residue mod p^2, residue mod p',p,2*p+1,x,x%p)
if sys.argv[1:]==['full']:
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'squares'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-march=native','-std=c++17',here/'square15.cpp','-o',exe],check=True)
        got=subprocess.check_output([exe],input=''.join(f'{p} 1\n' for p in edges),text=True)
        assert got==(here/'square15.txt').read_text()
