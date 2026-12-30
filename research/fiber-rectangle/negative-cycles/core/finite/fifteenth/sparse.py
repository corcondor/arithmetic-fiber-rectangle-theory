"""Prove the digit exclusions from the repository tables. No external packages."""
import os, sys, subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
base = here.parent
sys.path.insert(0,str(base/'thirteenth'))
from scan import read

def inputs():
    d,u,a,M = map(int,(base/'twelfth/root.txt').read_text().splitlines()[-1].split()[1::2])
    assert d == 512 and a == 17 + 22*u and M == 22*11**d and 0 <= u < 11**d
    assert sum(bool((u // 11**i) % 11) for i in range(512))==468
    tables, sec = read()
    periods = (12,24,48,240)
    for name,offset,scale in [('tail',a,22),('m',0,1),('m+1',-1,1)]:
        rows = []
        for k,h in enumerate(periods):
            for p,(U,W) in tables.items():
                if pow(11,h,p)!=1 or (k and pow(11,periods[k-1],p)==1):
                    continue
                if name=='tail' and p>=11:
                    W = {r for r in W if not r%2 or not sec[p,r]}
                D = {0,p-1}|U|W
                y = sorted((r-offset)*pow(scale,-1,p)%p for r in D)
                rows.append([k,p,len(y)]+y)
        assert len(rows)==17 and len({v[1] for v in rows})==17
        yield name, '17\n'+''.join(' '.join(map(str,v))+'\n' for v in rows)

def main():
    if not __debug__ or sys.argv[1:] not in ([],['quick']):
        sys.exit('Use python3 -B sparse.py [quick] with assertions')
    caps=(7,6,3) if sys.argv[1:] else (9,8,3)
    with TemporaryDirectory() as t:
        exe=Path(t)/'sparse'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        here/'sparse.cpp','-o',exe],check=True)
        for cap,(name,s) in zip(caps,inputs()):
            print(name,cap,flush=True)
            result=subprocess.check_output([exe,str(cap)],input=s,text=True)
            print(result,end='',flush=True)
            lines=result.splitlines()
            final=lines[-1].split()
            assert final[:2]==['period','240']
            counts=list(map(int,final[2:]))
            assert len(counts)==cap+1
            if name!='m+1':
                assert sum(counts[1:])==0
            else:
                seen=0
                for line in lines:
                    if not line.startswith('survivor '): continue
                    seen+=1
                    v=list(map(int,line.split()[1:]))
                    assert v==[0,1] or set(v[::2])<={238,239}
                assert seen==sum(counts[1:])
if __name__=='__main__':
    main()
