"""Search a stronger certificate over all negative fundamental discriminants."""
from math import isqrt
from pathlib import Path
import os,subprocess,sys,tempfile
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'fourteenth'))
from characters import load
from fields41 import primes, chi
if not __debug__:raise ValueError('enable assertions')

E={2,3}
for line in (here.parent/'fourteenth'/'residues.txt').read_text().splitlines():
    p,r,a,b=map(int,line.split())
    if r<=3 and not a and p!=43:E.add(p)
print('splitting conditions',sorted(E))
assert E=={2,3,5,7,349,443,619,9043}
B=32231
def square(a,p):
    return pow(a,p//2,p)==1
good=[p for p in primes(B) if p>3 and square(2,p) and square(3,p)]
def products(x=1,idx=0):
    yield x
    for j in range(idx,len(good)):
        p=good[j]
        if x*p>B:break
        yield from products(x*p,j+1)
ds=sorted(d for d in products() if d%8==7 and all(square(-d,p) for p in E if p>2))
print('candidates',ds)
bad={8231:(6772,2),12071:(1039,3),21839:(4255,1),24239:(8503,1)}
assert ds==list(bad)+[B]
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'seed'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',here/'seed.cpp','-o',exe],check=True)
    lines=''.join(f'{p} {i}\n' for p,(i,r) in bad.items())
    out=list(map(int,subprocess.check_output([exe],input=lines,text=True).split()))
    assert out==[0]*4
for p,(i,r) in bad.items():
    assert p in good and 1<=i<p-1 and square(i-r,p)
    print('D',-p,'seed zero',i,'shift',r,'sign',1)
data=load()
assert B==167*193 and all(data[q]==(set(),set()) for q in (167,193))
for a in (0,-1):
    for b in (0,-1):
        n=a+167*((b-a)*pow(167,-1,193)%193)
        assert [chi(n-r) for r in (1,2,3)]==[-1]*3
print('least absolute discriminant for this test',B)
