"""CRT certificate. Run ./scan via this script, Python >=3.10 with assertions."""
from math import prod
import sys
import subprocess
from moments import read

BOUND = 10**180
SCALE = 1<<64


def main():
    bad = {p:sorted({0,p-1}|u|w) for p,(u,w) in read().items()}
    base = sorted(bad,key=lambda p:(len(bad[p]),-p))[:56]
    assert all(bad[p]==[0,p-1] for p in base) and len(base)==56
    Q = prod(base)
    assert Q>BOUND
    terms = []
    lines = [str(BOUND*SCALE//Q)]
    for p in base:
        u = Q//p
        unit = u*pow(u,-1,p)
        row = [unit*r%Q for r in bad[p]]
        terms.append(row)
        lines.append(' '.join(map(str,[len(row)]+[x*SCALE//Q for x in row])))
    print('bound',BOUND,'modulus',Q)
    print('primes',*base)
    print('half sizes',*[prod(map(len,terms[i:52:2])) for i in (0,1)])
    print('full combinations',prod(map(len,terms)))
    result = subprocess.run([sys.argv[1] if len(sys.argv)>1 else './scan'],input='\n'.join(lines)+'\n',text=True,
                            stdout=subprocess.PIPE,check=True)
    items = result.stdout.splitlines()
    assert items.pop()=='END'
    ans = []
    for line in items:
        a,b,mask = map(int,line.split())
        z = sum(terms[52+j][(mask>>j)&1] for j in range(4))
        for h,idx in enumerate((a,b)):
            for row in terms[h:52:2]:
                idx,r = divmod(idx,len(row))
                z += row[r]
            assert idx==0
        n = z%Q
        assert all(n%p in bad[p] for p in base)
        ans.append(n)
    assert len(ans)==len(set(ans)) and 0 in ans
    print('candidates including zero and rounding slack',len(ans))
    ans = [n for n in ans if 2<=n<=BOUND]
    print('after exact cut',len(ans))
    for p in sorted(set(bad)-set(base),reverse=True):
        if not ans:
            break
        ans = [n for n in ans if n%p in bad[p]]
        print('after',p,len(ans))
    assert not ans
    print('no survivors')


if __name__ == '__main__':
    main()
