"""Verify the first nonintegral coefficient of the inverse parameter. Python 3.10+."""
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
if sys.argv[1:] not in ([],["full"]):
    raise SystemExit("python3 -B uniformizer.py [full]")
rows=Path("uniformizer.txt").read_text()
data=[tuple(map(int,line.split())) for line in rows.splitlines()]
primes=[n for n in range(5,25001) if all(n%i for i in range(2,isqrt(n)+1))]
assert [r[0] for r in data]==primes
other=[]
for f in ("../sixth/spectrum.txt","../seventh/primes.txt","../eighth/primes.txt"):
    other.extend(tuple(map(int,s.split()[:2])) for s in Path(f).read_text().splitlines())
assert other==[r[:2] for r in data if r[0]<=10000]
for p,g,k,h,delta,z in data:
    assert k==(1 if g else 2)
    assert 0<=h<p and delta==(h-(1 if k==1 else -9))%p!=0
    assert 0<=z<p and k*z%p==delta and g==(4*delta%p if k==1 else 0)
ex=[r for r in data if r[2]==2]
assert len(data)==2760 and len(other)==1227
assert ex==[(61,0,2,35,44,22),(2713,0,2,1663,1672,836)]
print("tested primes",len(data),"previous gamma checks",len(other))
for p,g,k,h,delta,z in ex:
    print("p",p,"index",k*p,"h",h,"delta",delta,"epsilon",z,"g[2p+1]/p mod p",-16*delta%p)
limit=25000 if sys.argv[1:] else 10000
with TemporaryDirectory() as d:
    exe=os.path.join(d,"uniformizer")
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-march=native",
                    "uniformizer.cpp","-o",exe],check=True)
    got=subprocess.check_output([exe,str(limit)],text=True)
    assert got=="".join(line for line in rows.splitlines(keepends=True) if int(line.split()[0])<=limit)
    print("recomputed through",limit,"including independent exceptional checks")
