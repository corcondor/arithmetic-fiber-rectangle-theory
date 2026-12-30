"""Enlarged interval for the possible nonnegative root."""
import sys, os, subprocess, tempfile
from pathlib import Path
from math import prod
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'fourteenth'))
from characters import load

def lift():
    digits,q,old,modulus=map(int,(here.parent/'twelfth'/'root.txt').read_text().splitlines()[-1].split()[1::2])
    assert digits==512 and modulus==22*11**digits and 0<=q<11**512 and old==17+22*q
    vals=[tuple(map(int,l.split())) for l in (here/'samples.txt').read_text().splitlines()]
    h=11**256
    for a,b,x in vals:assert 0<=x<11**a
    (a,b,x),(c,d,y)=vals
    assert (a,b)==(512,q+h) and (c,d)==(768,q)
    assert x%h==0 and y%(h*h)==0
    slope=(x//h)%h
    assert slope%11==5
    t=-(y//(h*h))*pow(slope,-1,h)%h
    root=q+h*h*t
    assert (y+h*h*t*slope)%(h**3)==0
    assert 0<root<h**3 and root%11**512==q
    print('digits',768,'alpha',root)
    print('first 8 digits after 512, lower first',*[t//11**i%11 for i in range(8)])
    print('nonzero positions through 768',sum(bool(root//11**i%11) for i in range(768)))
    return root

def moduli():
    data=load()
    rows=(here.parent/'twelfth'/'second.txt').read_text().splitlines()
    pairs={(v[0],v[1]) for v in map(lambda line:list(map(int,line.split())),rows) if not v[-2] and v[-1]}
    Q=sorted([q for q,(u,w) in data.items() if q>=13 and not u and all(r%2 and (q,r) in pairs for r in w)]+[14407],reverse=True)
    assert len(Q)>=60
    return Q

def test(root,exp=1003):
    a=17+22*root
    M=22*11**768
    large=moduli()
    Q=large[:54]
    print('primes',*Q)
    P=prod(Q)
    S=1<<64
    start=-a*pow(M,-1,P)%P
    T=(10**exp-a)//M
    assert 0<T<P and M>a>0
    cs=[-pow(M*(P//p),-1,p)%p for p in Q]
    weights=[S*c//p for p,c in zip(Q,cs)]
    whole=[P//p*c for p,c in zip(Q,cs)]
    offset=(S*start//P+55)%S
    width=S*T//P+55
    print('floor and wrap, width',offset,width)
    with tempfile.TemporaryDirectory() as d:
        out=Path(d)/'windows'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',here/'windows.cpp','-o',out],check=True)
        params=' '.join(map(str,[offset,width]+weights))+'\n'
        lines=subprocess.check_output([out],input=params,text=True).splitlines()
    masks=list(map(int,lines))
    assert len(set(masks))==len(masks)
    survivors=[]
    for mask in masks:
        assert 0<=mask<1<<len(Q)
        y=(start+sum(w for i,w in enumerate(whole) if mask>>i&1))%P
        if y<=T:survivors.append(a+M*y)
    print('window hits and exact interval hits',len(masks),len(survivors))
    for p in large[54:]:
        if not survivors:break
        survivors=[x for x in survivors if x%p in (0,p-1)]
        print('after',p,'survivors',len(survivors))
    assert not survivors
    print('no positive integer zero off 0, -1 modulo 11 through 10^'+str(exp))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    test(lift())
