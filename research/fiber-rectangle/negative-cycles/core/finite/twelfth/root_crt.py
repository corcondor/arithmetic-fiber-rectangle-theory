"""Bounds for a nonnegative integer lift, Python 3.10+ and a C++17 compiler."""
import os
import subprocess
import sys
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

here=Path(__file__).resolve().parent
base=here.parent
sys.path.insert(0,str(base/'eighth'))
import bounds


def main():
    cwd=Path.cwd()
    try:
        os.chdir(base/'eighth')
        data=bounds.read()
    finally:
        os.chdir(cwd)
    line=(here/'root.txt').read_text().splitlines()[-1].split()
    n,q,a,M=map(int,line[1::2])
    assert M==22*11**n and a==17+22*q and 0<a<M
    good=sorted([p for p,(u,w) in data.items() if not u and not w],reverse=True)[:52]
    print('good primes',len(good),*good)
    P=prod(good)
    scale=1<<64
    v0=(-a*pow(M,-1,P))%P
    v=[(-pow(M*(P//p),-1,p))%p for p in good]
    weights=[v0*scale//P]+[b*scale//p for p,b in zip(good,v)]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'crt'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',here/'root_crt.cpp','-o',exe],check=True)
        line=' '.join(map(str,[len(good)]+weights))
        lo,hi=map(int,subprocess.check_output([exe],input=line,text=True).split())
    assert hi+len(weights)<=scale and lo>0
    lower=(lo*P*M+scale-1)//scale+a
    t=len(str(lower))-1
    assert 10**t<lower<10**(t+1)
    print('subset extrema',lo,hi)
    print('no positive integer zero off 0, -1 modulo 11 through 10^'+str(t))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
