"""Smallest fundamental discriminant with every tested prime split."""
from norms import fundamental, prime
ps=[p for p in range(5,104) if p!=11 and prime(p)]
assert len(ps)==24
print('tested primes:',*ps)
M=1
rows=[0]
for p in ps[:6]:
    qr={i*i%p for i in range(1,p)}
    rows=[a+M*k for a in rows for k in range(p) if (a+M*k)%p in qr]
    M*=p
    print('CRT modulus, residues:',M,len(rows))
rows.sort()
for k in range(100):
    # Map positive representatives to the negative side of the same annulus.
    candidates=[]
    for a in rows:
        for D in (a+k*M,a-(k+1)*M):
            if D!=1 and all(pow(D,p//2,p)==1 for p in ps[6:]) and fundamental(D):
                candidates.append(D)
    if candidates:
        best=min(map(abs,candidates))
        print('first absolute value, all ties:',best,*[x for x in candidates if abs(x)==best])
        break
else:raise AssertionError

assert best==285369159 and -best in candidates
