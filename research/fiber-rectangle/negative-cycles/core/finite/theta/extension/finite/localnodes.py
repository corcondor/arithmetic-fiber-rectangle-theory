from pathlib import Path
from math import isqrt
def data(e):
 def prime(q):return all(q%i for i in range(2,isqrt(q)+1))
 z={p:[] for p in range(11,10000)if prime(p)}
 z[14407]=[]
 for line in (Path(__file__).parent/'nodes.dat').read_text().splitlines():
  p,r,j,B,w=map(int,line.split())
  if j==2 and r%2==e:continue
  z[p].append((B,w))
 # The three omitted primes; allow a whole residue for two coalescing roots.
 z[13]=[(2,70)]
 if e==0:
  z[13].append((2,126))
  z[19]=[(1,8)]
 z[509]=[(1,56)]
 assert len(z)==1226
 return z
